#!/usr/bin/env python3
"""Unduh segmen CNV open-access GDC MMRF-COMMPASS + lengkapi 5 MAF hilang.
Pekerja F2-1, fase 2 integrasi data double-hit myeloma.
Metode: GET https://api.gdc.cancer.gov/data/{file_id} per file, satu koneksi
HTTPS dipakai ulang (http.client), retry maks 3x, jeda 1 detik antar retry.
Verifikasi: ukuran file di disk harus sama dengan file_size di manifest.
Manifest tidak memuat md5sum, jadi MD5 tidak dapat diverifikasi.
Resume: file yang sudah ada dengan ukuran benar dilewati.
Manifest dibaca dari data/manifests/ di repo ini; unduhan ditulis
ke data/raw/ (diabaikan git). Output log JSONL:
data/raw/cnv_download_detail.jsonl + data/raw/cnv_download_summary.json
"""
import http.client
import json
import os
import ssl
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MANIFESTS = os.path.join(ROOT, "data", "manifests")
RAW = os.path.join(ROOT, "data", "raw")
CNSEG_DIR = os.path.join(RAW, "cnseg")
MAF_DIR = os.path.join(RAW, "maf")
DETAIL_LOG = os.path.join(RAW, "cnv_download_detail.jsonl")

HOST = "api.gdc.cancer.gov"
MAX_RETRY = 3
RETRY_SLEEP = 1.0


def load_hits(*files):
    hits = []
    for f in files:
        with open(os.path.join(MANIFESTS, f)) as fh:
            hits.extend(json.load(fh)["data"]["hits"])
    return hits


def download_one(conn, file_id, dest, expected_size):
    """Return (ok, bytes_written, status, error)."""
    last_err = None
    for attempt in range(1, MAX_RETRY + 1):
        try:
            conn.request("GET", "/data/" + file_id, headers={"User-Agent": "muse-f2-1-cnseg-download"})
            resp = conn.getresponse()
            if resp.status != 200:
                resp.read()
                last_err = "HTTP %d" % resp.status
                time.sleep(RETRY_SLEEP)
                continue
            tmp = dest + ".part"
            n = 0
            with open(tmp, "wb") as fh:
                while True:
                    chunk = resp.read(65536)
                    if not chunk:
                        break
                    fh.write(chunk)
                    n += len(chunk)
            resp.read()
            if n != expected_size:
                os.remove(tmp)
                last_err = "size mismatch: got %d expected %d" % (n, expected_size)
                time.sleep(RETRY_SLEEP)
                continue
            os.replace(tmp, dest)
            return True, n, 200, None
        except Exception as e:  # koneksi putus, buat ulang di pemanggil
            last_err = "exception: %s" % e
            time.sleep(RETRY_SLEEP)
            return False, 0, 0, last_err
    return False, 0, 0, last_err


def main():
    cnv = load_hits("gdc_cnseg_open_manifest_p0.json", "gdc_cnseg_open_manifest_p1.json")
    maf = load_hits("gdc_maf_manifest_p0.json", "gdc_maf_manifest_p1.json")
    os.makedirs(CNSEG_DIR, exist_ok=True)
    os.makedirs(MAF_DIR, exist_ok=True)

    jobs = []
    for h in cnv:
        jobs.append(("cnv", h["file_id"], os.path.join(CNSEG_DIR, h["file_name"]), h["file_size"]))
    ondisk_maf = set(os.listdir(MAF_DIR))
    for h in maf:
        if h["file_name"] not in ondisk_maf:
            jobs.append(("maf", h["file_id"], os.path.join(MAF_DIR, h["file_name"]), h["file_size"]))

    stats = {"cnv_ok": 0, "cnv_fail": 0, "cnv_skip": 0, "maf_ok": 0, "maf_fail": 0,
             "bytes_downloaded": 0, "failed": []}
    t0 = time.time()
    conn = http.client.HTTPSConnection(HOST, timeout=120)
    detail = open(DETAIL_LOG, "a")

    for i, (kind, fid, dest, size) in enumerate(jobs, 1):
        if os.path.exists(dest) and os.path.getsize(dest) == size:
            stats["cnv_skip" if kind == "cnv" else "maf_ok"] += 0  # placeholder, dihitung di bawah
            if kind == "cnv":
                stats["cnv_skip"] += 1
            continue
        ok, n, status, err = download_one(conn, fid, dest, size)
        if not ok and err and err.startswith("exception"):
            # koneksi rusak, buat koneksi baru dan coba sekali lagi di luar loop retry
            try:
                conn.close()
            except Exception:
                pass
            conn = http.client.HTTPSConnection(HOST, timeout=120)
            ok, n, status, err = download_one(conn, fid, dest, size)
        rec = {"n": i, "kind": kind, "file_id": fid, "file": os.path.basename(dest),
               "expected_size": size, "ok": ok, "bytes": n, "error": err,
               "ts": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        detail.write(json.dumps(rec) + "\n")
        detail.flush()
        if ok:
            stats["bytes_downloaded"] += n
            stats["cnv_ok" if kind == "cnv" else "maf_ok"] += 1
        else:
            stats["cnv_fail" if kind == "cnv" else "maf_fail"] += 1
            stats["failed"].append({"kind": kind, "file_id": fid,
                                    "file": os.path.basename(dest),
                                    "expected_size": size, "error": err})
        if i % 100 == 0:
            print("progress %d/%d ok_cnv=%d fail_cnv=%d skip_cnv=%d ok_maf=%d fail_maf=%d elapsed=%.0fs"
                  % (i, len(jobs), stats["cnv_ok"], stats["cnv_fail"], stats["cnv_skip"],
                     stats["maf_ok"], stats["maf_fail"], time.time() - t0), flush=True)

    detail.close()
    try:
        conn.close()
    except Exception:
        pass
    stats["elapsed_sec"] = round(time.time() - t0, 1)
    stats["total_jobs"] = len(jobs)
    stats["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    with open(os.path.join(RAW, "cnv_download_summary.json"), "w") as fh:
        json.dump(stats, fh, indent=2)
    print(json.dumps(stats, indent=2))
    return 0 if (stats["cnv_fail"] == 0 and stats["maf_fail"] == 0) else 1


if __name__ == "__main__":
    sys.exit(main())
