#!/usr/bin/env python3
"""
High-speed multi-connection resumable downloader for GEO & cBioPortal datasets.
Uses parallel HTTP Range requests (fallback to single stream if server refuses Range)
and runs multiple files/chunks concurrently.
"""
import os
import sys
import time
import math
import requests
from concurrent.futures import ThreadPoolExecutor, as_completed

RAW_DIR = r".\data\raw"
os.makedirs(RAW_DIR, exist_ok=True)

TARGETS = [
    ("GSE132509_cell_annotations.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132509/suppl/GSE132509_cell_annotations.tsv.gz"),
    ("GSE132509_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132509/matrix/GSE132509_series_matrix.txt.gz"),
    ("GSE132509_filelist.txt", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132509/suppl/filelist.txt"),
    ("GSE154109_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154109/matrix/GSE154109_series_matrix.txt.gz"),
    ("GSE154109_filelist.txt", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154109/suppl/filelist.txt"),
    ("GSE13351_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13351/matrix/GSE13351_series_matrix.txt.gz"),
    ("GSE28460_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE28nnn/GSE28460/matrix/GSE28460_series_matrix.txt.gz"),
    ("all_phase2_target_2018_pub.tar.gz", "https://datahub.assets.cbioportal.org/all_phase2_target_2018_pub.tar.gz"),
    ("GSE132509_RAW.tar", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132509/suppl/GSE132509_RAW.tar"),
    ("GSE154109_RAW.tar", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154109/suppl/GSE154109_RAW.tar"),
]

HEADERS = {"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"}

def download_chunk(url, start, end, part_path):
    if os.path.exists(part_path) and os.path.getsize(part_path) == (end - start + 1):
        return end - start + 1
    for attempt in range(6):
        try:
            h = dict(HEADERS)
            h["Range"] = f"bytes={start}-{end}"
            with requests.get(url, headers=h, stream=True, timeout=(15, 60)) as r:
                if r.status_code not in (200, 206):
                    raise RuntimeError(f"HTTP {r.status_code}")
                tmp = part_path + ".tmp"
                got = 0
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=131072):
                        if chunk:
                            f.write(chunk)
                            got += len(chunk)
                if got == (end - start + 1) or r.status_code == 200:
                    os.replace(tmp, part_path)
                    return got
        except Exception as e:
            time.sleep(min(2 ** attempt, 10))
    raise RuntimeError(f"Failed chunk {start}-{end} for {url}")

def download_file(name, url, threads=12, chunk_mb=4):
    dest = os.path.join(RAW_DIR, name)
    r = requests.head(url, headers=HEADERS, allow_redirects=True, timeout=20)
    total = int(r.headers.get("Content-Length", "0"))
    accept_ranges = r.headers.get("Accept-Ranges", "").lower() == "bytes"

    if os.path.exists(dest) and total > 0 and os.path.getsize(dest) == total:
        print(f"[SKIP] {name} already complete ({total/1e6:.2f} MB)", flush=True)
        return True

    t0 = time.time()
    if total > 2 * 1024 * 1024 and accept_ranges:
        chunk_size = chunk_mb * 1024 * 1024
        n_chunks = math.ceil(total / chunk_size)
        part_dir = dest + ".parts"
        os.makedirs(part_dir, exist_ok=True)
        tasks = []
        for idx in range(n_chunks):
            s = idx * chunk_size
            e = min(total - 1, s + chunk_size - 1)
            part_path = os.path.join(part_dir, f"part_{idx:04d}")
            tasks.append((idx, s, e, part_path))

        print(f"[START] {name} ({total/1e6:.2f} MB, {n_chunks} chunks, {threads} threads)...", flush=True)
        done_bytes = 0
        with ThreadPoolExecutor(max_workers=threads) as ex:
            futs = {ex.submit(download_chunk, url, s, e, p): (idx, e - s + 1) for idx, s, e, p in tasks}
            for fut in as_completed(futs):
                idx, expected = futs[fut]
                got = fut.result()
                done_bytes += got
                dt = max(time.time() - t0, 0.01)
                if idx % max(1, n_chunks // 5) == 0 or done_bytes >= total:
                    print(f"  {name}: {done_bytes/1e6:.1f}/{total/1e6:.1f} MB ({done_bytes/1024/dt:.0f} KB/s)", flush=True)

        tmp_final = dest + ".assembling"
        with open(tmp_final, "wb") as out:
            for _, _, _, part_path in tasks:
                with open(part_path, "rb") as pf:
                    while True:
                        buf = pf.read(4 * 1024 * 1024)
                        if not buf:
                            break
                        out.write(buf)
        os.replace(tmp_final, dest)
        for _, _, _, part_path in tasks:
            try:
                os.remove(part_path)
            except OSError:
                pass
        try:
            os.rmdir(part_dir)
        except OSError:
            pass
    else:
        print(f"[START-1T] {name} ({total/1e6:.2f} MB)...", flush=True)
        for attempt in range(5):
            try:
                with requests.get(url, headers=HEADERS, stream=True, timeout=(15, 120)) as req:
                    req.raise_for_status()
                    with open(dest + ".tmp", "wb") as f:
                        for chunk in req.iter_content(chunk_size=131072):
                            if chunk:
                                f.write(chunk)
                os.replace(dest + ".tmp", dest)
                break
            except Exception as e:
                print(f"  retry {attempt+1} for {name}: {e}", flush=True)
                time.sleep(3)

    sz = os.path.getsize(dest)
    dt = max(time.time() - t0, 0.01)
    print(f"[DONE] {name}: {sz/1e6:.2f} MB in {dt:.1f}s ({sz/1024/dt:.0f} KB/s)", flush=True)
    return True

if __name__ == "__main__":
    only = set(sys.argv[1:]) if len(sys.argv) > 1 else None
    for name, url in TARGETS:
        if only and name not in only:
            continue
        try:
            download_file(name, url, threads=12, chunk_mb=4)
        except Exception as e:
            print(f"[ERROR] {name}: {e}", flush=True)
    print("DOWNLOAD_BATCH_FINISHED", flush=True)
