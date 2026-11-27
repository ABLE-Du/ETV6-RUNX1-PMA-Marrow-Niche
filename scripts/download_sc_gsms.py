#!/usr/bin/env python3
"""
Targeted high-concurrency GSM downloader for:
  - GSE132509: 4 ETV6-RUNX1 + 3 PBMMC healthy pediatric BM samples (21 files, ~110 MB)
  - GSE154109: 4 Healthy BM + 7 Pediatric ALL BM samples (33 files, ~86 MB)
Saves directly in Seurat Read10X-ready per-sample folders under data/raw/scRNA/.
"""
import os
import time
import math
import requests
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE = r".\data\raw\scRNA"
HEADERS = {"User-Agent": "Mozilla/5.0"}

GSE132509_SAMPLES = [
    ("GSM3872434", "ETV6-RUNX1_1"),
    ("GSM3872435", "ETV6-RUNX1_2"),
    ("GSM3872436", "ETV6-RUNX1_3"),
    ("GSM3872437", "ETV6-RUNX1_4"),
    ("GSM3872442", "PBMMC_1"),
    ("GSM3872443", "PBMMC_2"),
    ("GSM3872444", "PBMMC_3"),
]

GSE154109_SAMPLES = [
    ("GSM4664009", "0064", "Healthy_1"),
    ("GSM4664010", "3958", "Healthy_2"),
    ("GSM4664011", "5286", "Healthy_3"),
    ("GSM4664012", "7903", "Healthy_4"),
    ("GSM4664021", "1236", "ALL_1"),
    ("GSM4664022", "1199", "ALL_2"),
    ("GSM4664023", "1167", "ALL_3"),
    ("GSM4664024", "1308", "ALL_4"),
    ("GSM4664025", "1281", "ALL_5"),
    ("GSM4664026", "1277", "ALL_6"),
    ("GSM4664027", "1209", "ALL_7"),
]

def gsm_url(gsm, fname):
    prefix = gsm[:-3] + "nnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}/{gsm}/suppl/{fname}"

def build_jobs():
    jobs = []
    for gsm, label in GSE132509_SAMPLES:
        sdir = os.path.join(BASE, "GSE132509", label)
        os.makedirs(sdir, exist_ok=True)
        for remote_suf, local_name in [
            ("barcodes.tsv.gz", "barcodes.tsv.gz"),
            ("genes.tsv.gz", "genes.tsv.gz"),
            ("matrix.mtx.gz", "matrix.mtx.gz"),
        ]:
            rf = f"{gsm}_{label}.{remote_suf}"
            jobs.append((f"GSE132509/{label}/{local_name}", gsm_url(gsm, rf), os.path.join(sdir, local_name)))

    for gsm, code, label in GSE154109_SAMPLES:
        sdir = os.path.join(BASE, "GSE154109", label)
        os.makedirs(sdir, exist_ok=True)
        for remote_suf, local_name in [
            ("barcodes.tsv.gz", "barcodes.tsv.gz"),
            ("features.tsv.gz", "features.tsv.gz"),
            ("matrix.mtx.gz", "matrix.mtx.gz"),
        ]:
            rf = f"{gsm}_{code}_{remote_suf}"
            jobs.append((f"GSE154109/{label}/{local_name}", gsm_url(gsm, rf), os.path.join(sdir, local_name)))
    return jobs

def fetch_range(url, s, e, p):
    if os.path.exists(p) and os.path.getsize(p) == (e - s + 1):
        return e - s + 1
    for attempt in range(6):
        try:
            h = dict(HEADERS)
            h["Range"] = f"bytes={s}-{e}"
            with requests.get(url, headers=h, stream=True, timeout=(15, 60)) as r:
                if r.status_code not in (200, 206):
                    raise RuntimeError(f"HTTP {r.status_code}")
                tmp = p + ".tmp"
                got = 0
                with open(tmp, "wb") as f:
                    for ch in r.iter_content(131072):
                        if ch:
                            f.write(ch)
                            got += len(ch)
                if got == (e - s + 1) or r.status_code == 200:
                    os.replace(tmp, p)
                    return got
        except Exception:
            time.sleep(min(2 ** attempt, 8))
    raise RuntimeError(f"Range fail {url} {s}-{e}")

def download_one(tag, url, dest):
    for attempt in range(4):
        try:
            head = requests.head(url, headers=HEADERS, allow_redirects=True, timeout=20)
            total = int(head.headers.get("Content-Length", "0"))
            if os.path.exists(dest) and total > 0 and os.path.getsize(dest) == total:
                return (tag, total, "SKIP")
            if total > 3 * 1024 * 1024 and head.headers.get("Accept-Ranges", "").lower() == "bytes":
                cs = 3 * 1024 * 1024
                nc = math.ceil(total / cs)
                pdir = dest + ".parts"
                os.makedirs(pdir, exist_ok=True)
                parts = []
                with ThreadPoolExecutor(max_workers=4) as subex:
                    futs = []
                    for i in range(nc):
                        s = i * cs
                        e = min(total - 1, s + cs - 1)
                        pp = os.path.join(pdir, f"p{i:03d}")
                        parts.append(pp)
                        futs.append(subex.submit(fetch_range, url, s, e, pp))
                    for f in futs:
                        f.result()
                with open(dest + ".tmp", "wb") as out:
                    for pp in parts:
                        with open(pp, "rb") as pf:
                            out.write(pf.read())
                os.replace(dest + ".tmp", dest)
                for pp in parts:
                    try: os.remove(pp)
                    except OSError: pass
                try: os.rmdir(pdir)
                except OSError: pass
            else:
                with requests.get(url, headers=HEADERS, stream=True, timeout=(15, 90)) as r:
                    r.raise_for_status()
                    with open(dest + ".tmp", "wb") as f:
                        for ch in r.iter_content(131072):
                            if ch:
                                f.write(ch)
                os.replace(dest + ".tmp", dest)
            return (tag, os.path.getsize(dest), "OK")
        except Exception as e:
            if attempt == 3:
                return (tag, 0, f"ERR:{e}")
            time.sleep(2)

if __name__ == "__main__":
    t0 = time.time()
    jobs = build_jobs()
    print(f"Starting targeted download of {len(jobs)} 10x files...", flush=True)
    done_mb = 0.0
    errs = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(download_one, t, u, d): t for t, u, d in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            tag, sz, st = fut.result()
            done_mb += sz / 1e6
            if st.startswith("ERR"):
                errs.append((tag, st))
            if sz > 1_000_000 or st.startswith("ERR") or i % 10 == 0 or i == len(jobs):
                dt = max(time.time() - t0, 0.1)
                print(f"[{i}/{len(jobs)}] {st:4s} {tag} ({sz/1e6:.2f} MB) | cum={done_mb:.1f} MB ({done_mb*1024/dt:.0f} KB/s)", flush=True)
    print(f"FINISHED in {time.time()-t0:.1f}s | Total={done_mb:.1f} MB | Errors={len(errs)}", flush=True)
    for e in errs:
        print("  ERROR:", e, flush=True)
