#!/usr/bin/env python3
"""
Selectively extract GDSC2_Expr & GDSC2_Res (105 MB instead of 687 MB) from OSF DataFiles.zip
using parallel HTTP Range downloads.
"""
import os
import io
import math
import time
import zlib
import struct
import zipfile
import requests
from concurrent.futures import ThreadPoolExecutor, as_completed

OUT_DIR = r".\data\raw\oncoPredict_GDSC2"
os.makedirs(OUT_DIR, exist_ok=True)
OSF_URL = "https://osf.io/download/temyk/"

TARGETS = {
    "DataFiles/DataFiles/Training Data/GDSC2_Expr (RMA Normalized and Log Transformed).rds": "GDSC2_Expr.rds",
    "DataFiles/DataFiles/Training Data/GDSC2_Res.rds": "GDSC2_Res.rds",
    "DataFiles/DataFiles/GLDS/GDSCv2/screened_compunds_rel_8.2.csv": "GDSC2_compounds.csv",
}

class RemoteFile(io.RawIOBase):
    def __init__(self, url):
        r = requests.head(url, allow_redirects=True, timeout=20)
        self.url = r.url
        self.size = int(r.headers["Content-Length"])
        self.pos = 0
    def readable(self): return True
    def seekable(self): return True
    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET: self.pos = offset
        elif whence == io.SEEK_CUR: self.pos += offset
        elif whence == io.SEEK_END: self.pos = self.size + offset
        return self.pos
    def tell(self): return self.pos
    def read(self, n=-1):
        if n == 0 or self.pos >= self.size: return b""
        end = self.size - 1 if n < 0 else min(self.size - 1, self.pos + n - 1)
        r = requests.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"}, timeout=30)
        data = r.content
        self.pos += len(data)
        return data

def fetch_chunk(url, s, e):
    for attempt in range(6):
        try:
            r = requests.get(url, headers={"Range": f"bytes={s}-{e}"}, timeout=(15, 90))
            if r.status_code in (200, 206) and len(r.content) == (e - s + 1):
                return r.content
        except Exception:
            time.sleep(min(2 ** attempt, 10))
    raise RuntimeError(f"Chunk failed {s}-{e}")

def main():
    rf = RemoteFile(OSF_URL)
    url = rf.url
    with zipfile.ZipFile(rf) as zf:
        infos = {info.filename: info for info in zf.infolist()}

    for zname, outname in TARGETS.items():
        dest = os.path.join(OUT_DIR, outname)
        info = infos[zname]
        if os.path.exists(dest) and os.path.getsize(dest) == info.file_size:
            print(f"[SKIP] {outname} ({info.file_size/1e6:.2f} MB)", flush=True)
            continue

        # Read local file header (30 bytes) to find exact compressed payload start
        hdr = fetch_chunk(url, info.header_offset, info.header_offset + 29)
        _, _, _, _, _, _, _, _, _, fname_len, extra_len = struct.unpack("<IHHHHHIIIHH", hdr)
        data_start = info.header_offset + 30 + fname_len + extra_len
        data_end = data_start + info.compress_size - 1

        print(f"[START] {outname}: comp={info.compress_size/1e6:.2f} MB, type={info.compress_type}", flush=True)
        t0 = time.time()
        chunk_sz = 2 * 1024 * 1024
        n_chunks = math.ceil(info.compress_size / chunk_sz)
        ranges = []
        for i in range(n_chunks):
            s = data_start + i * chunk_sz
            e = min(data_end, s + chunk_sz - 1)
            ranges.append((i, s, e))

        bufs = [None] * n_chunks
        got = 0
        with ThreadPoolExecutor(max_workers=12) as ex:
            futs = {ex.submit(fetch_chunk, url, s, e): i for i, s, e in ranges}
            for fut in as_completed(futs):
                idx = futs[fut]
                bufs[idx] = fut.result()
                got += len(bufs[idx])
                if idx % max(1, n_chunks // 5) == 0 or got >= info.compress_size:
                    dt = max(time.time() - t0, 0.1)
                    print(f"  {outname}: {got/1e6:.1f}/{info.compress_size/1e6:.1f} MB ({got/1024/dt:.0f} KB/s)", flush=True)

        raw_bytes = b"".join(bufs)
        if info.compress_type == zipfile.ZIP_DEFLATED:
            out_bytes = zlib.decompress(raw_bytes, -15)
        elif info.compress_type == zipfile.ZIP_STORED:
            out_bytes = raw_bytes
        else:
            raise RuntimeError(f"Unsupported compress_type {info.compress_type}")

        assert len(out_bytes) == info.file_size, f"Size mismatch {len(out_bytes)} != {info.file_size}"
        with open(dest + ".tmp", "wb") as f:
            f.write(out_bytes)
        os.replace(dest + ".tmp", dest)
        print(f"[DONE] {outname}: {len(out_bytes)/1e6:.2f} MB in {time.time()-t0:.1f}s", flush=True)
    print("GDSC2_FETCH_DONE", flush=True)

if __name__ == "__main__":
    main()
