"""Fetch real 2014-2015 Southern Indian Ocean Argo GDAC and MEOP Seal CTD surface profiles.

Strict blinding note:
This script ONLY fetches and QC-filters raw in-situ profiles and reports metadata counts
(total rows, unique platforms/profiles, QC pass rates, date bounds). It does NOT compare
against OISST or GISS or compute any scientific bias statistics.
"""

from __future__ import annotations

import csv
import io
import json
import time
import urllib.parse
import urllib.request
from datetime import date, timedelta
from pathlib import Path

import numpy as np

# Pre-registered SIO domain and OISST time window
LAT_MIN, LAT_MAX = -42.0, -20.0
LON_MIN, LON_MAX = 50.0, 115.0
PRES_MIN, PRES_MAX = 0.0, 10.0
START_DATE = date(2014, 3, 8)
END_DATE = date(2015, 7, 29)

ARGO_BASE = "https://erddap.ifremer.fr/erddap/tabledap/ArgoFloats.csv"
MEOP_BASE = "https://erddap.emodnet-physics.eu/erddap/tabledap/EP_ERD_MEO_ALLP_AL_PP_GLO.csv"


def _month_chunks(start: date, end: date) -> list[tuple[date, date]]:
    chunks = []
    cur = start
    while cur <= end:
        nxt = min(end, cur + timedelta(days=30))
        chunks.append((cur, nxt))
        cur = nxt + timedelta(days=1)
    return chunks


def _fetch_text(url: str, timeout: int = 90, retries: int = 3) -> str:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "mh370-argo-seal-sst-research/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url}: {last_err}")


def _to_float(val: str) -> float:
    if val is None or val == "" or val.lower() == "nan":
        return np.nan
    try:
        return float(val)
    except ValueError:
        return np.nan


def _qc_ok(qc: str) -> bool:
    return qc.strip() in {"1", "2"}


def fetch_argo(out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    vars_str = (
        "platform_number,cycle_number,time,latitude,longitude,"
        "pres,pres_adjusted,temp,temp_adjusted,psal,psal_adjusted,"
        "temp_qc,temp_adjusted_qc,psal_qc,psal_adjusted_qc,"
        "pres_qc,pres_adjusted_qc,position_qc,data_mode"
    )
    # Profile accumulator keyed by (platform_number, cycle_number, date_str)
    profiles: dict[tuple[str, str, str], dict] = {}
    raw_rows = 0
    qc_passed_rows = 0

    chunks = _month_chunks(START_DATE, END_DATE)
    for idx, (d0, d1) in enumerate(chunks, 1):
        t0 = f"{d0.isoformat()}T00:00:00Z"
        t1 = f"{d1.isoformat()}T23:59:59Z"
        query = (
            f"{vars_str}"
            f"&time>={t0}&time<={t1}"
            f"&latitude>={LAT_MIN}&latitude<={LAT_MAX}"
            f"&longitude>={LON_MIN}&longitude<={LON_MAX}"
            f"&pres>={PRES_MIN}&pres<={PRES_MAX}"
        )
        url = ARGO_BASE + "?" + urllib.parse.quote(query, safe=",&=:-TZ.")
        text = _fetch_text(url, timeout=120, retries=3)
        reader = csv.reader(io.StringIO(text))
        header = next(reader, None)
        units = next(reader, None)
        if not header or not units:
            continue
        col = {name: i for i, name in enumerate(header)}
        for row in reader:
            if len(row) < len(header):
                continue
            raw_rows += 1
            if not _qc_ok(row[col["position_qc"]]):
                continue
            mode = row[col["data_mode"]].strip()
            use_adj = mode in {"D", "A"}

            pres = _to_float(row[col["pres_adjusted"]]) if (use_adj and _qc_ok(row[col["pres_adjusted_qc"]])) else np.nan
            if np.isnan(pres) and _qc_ok(row[col["pres_qc"]]):
                pres = _to_float(row[col["pres"]])

            temp = _to_float(row[col["temp_adjusted"]]) if (use_adj and _qc_ok(row[col["temp_adjusted_qc"]])) else np.nan
            if np.isnan(temp) and _qc_ok(row[col["temp_qc"]]):
                temp = _to_float(row[col["temp"]])

            psal = _to_float(row[col["psal_adjusted"]]) if (use_adj and _qc_ok(row[col["psal_adjusted_qc"]])) else np.nan
            if np.isnan(psal) and _qc_ok(row[col["psal_qc"]]):
                psal = _to_float(row[col["psal"]])

            lat = _to_float(row[col["latitude"]])
            lon = _to_float(row[col["longitude"]])
            if np.isnan(pres) or np.isnan(temp) or np.isnan(lat) or np.isnan(lon):
                continue
            if not (0.0 <= pres <= 10.0 and -2.0 <= temp <= 35.0):
                continue
            if not np.isnan(psal) and not (30.0 <= psal <= 40.0):
                psal = np.nan

            qc_passed_rows += 1
            plat = row[col["platform_number"]].strip()
            cyc = row[col["cycle_number"]].strip()
            tstr = row[col["time"]].strip()
            dstr = tstr[:10]
            key = (plat, cyc, dstr)
            rec = profiles.get(key)
            if rec is None:
                rec = {
                    "platform": plat,
                    "cycle": cyc,
                    "date": dstr,
                    "time": tstr,
                    "lat": lat,
                    "lon": lon,
                    "mode": mode,
                    "pres_list": [],
                    "temp_list": [],
                    "psal_list": [],
                }
                profiles[key] = rec
            rec["pres_list"].append(pres)
            rec["temp_list"].append(temp)
            rec["psal_list"].append(psal)
        print(f"  Argo chunk {idx}/{len(chunks)} ({d0}..{d1}): cumulative raw={raw_rows}, profiles={len(profiles)}", flush=True)

    # Collapse to per-profile arrays (shallowest valid + 0-10m mean)
    keys = sorted(profiles.keys(), key=lambda k: (profiles[k]["date"], k[0], k[1]))
    n = len(keys)
    platforms = np.empty(n, dtype="<U16")
    dates = np.empty(n, dtype="<U10")
    modes = np.empty(n, dtype="<U2")
    lats = np.empty(n, dtype=np.float64)
    lons = np.empty(n, dtype=np.float64)
    pres_shallow = np.empty(n, dtype=np.float64)
    temp_shallow = np.empty(n, dtype=np.float64)
    psal_shallow = np.empty(n, dtype=np.float64)
    temp_mean = np.empty(n, dtype=np.float64)
    psal_mean = np.empty(n, dtype=np.float64)

    for i, k in enumerate(keys):
        rec = profiles[k]
        p_arr = np.asarray(rec["pres_list"], dtype=np.float64)
        t_arr = np.asarray(rec["temp_list"], dtype=np.float64)
        s_arr = np.asarray(rec["psal_list"], dtype=np.float64)
        j = int(np.argmin(p_arr))
        platforms[i] = rec["platform"]
        dates[i] = rec["date"]
        modes[i] = rec["mode"]
        lats[i] = rec["lat"]
        lons[i] = rec["lon"]
        pres_shallow[i] = p_arr[j]
        temp_shallow[i] = t_arr[j]
        # Shallowest valid salinity
        valid_s = np.where(np.isfinite(s_arr))[0]
        if valid_s.size > 0:
            js = valid_s[int(np.argmin(p_arr[valid_s]))]
            psal_shallow[i] = s_arr[js]
            psal_mean[i] = float(np.nanmean(s_arr))
        else:
            psal_shallow[i] = np.nan
            psal_mean[i] = np.nan
        temp_mean[i] = float(np.mean(t_arr))

    out_path = out_dir / "argo_sio_20140308_20150729.npz"
    np.savez_compressed(
        out_path,
        platform=platforms,
        date=dates,
        mode=modes,
        lat=lats,
        lon=lons,
        pres_shallow=pres_shallow,
        temp_shallow=temp_shallow,
        psal_shallow=psal_shallow,
        temp_mean=temp_mean,
        psal_mean=psal_mean,
    )
    meta = {
        "source": ARGO_BASE,
        "raw_rows": raw_rows,
        "qc_passed_rows": qc_passed_rows,
        "n_profiles": n,
        "n_unique_platforms": int(len(np.unique(platforms))),
        "n_valid_salinity": int(np.sum(np.isfinite(psal_shallow))),
        "n_delayed_mode": int(np.sum(modes == "D")),
        "date_min": str(dates[0]) if n else None,
        "date_max": str(dates[-1]) if n else None,
        "file": str(out_path),
    }
    return meta


def fetch_meop(out_dir: Path) -> dict:
    out_dir.mkdir(parents=True, exist_ok=True)
    vars_str = (
        "PLATFORM_NUMBER,CYCLE_NUMBER,time,latitude,longitude,"
        "PRES,PRES_ADJUSTED,TEMP,TEMP_ADJUSTED,PSAL,PSAL_ADJUSTED,"
        "TEMP_QC,TEMP_ADJUSTED_QC,PSAL_QC,PSAL_ADJUSTED_QC,"
        "PRES_QC,PRES_ADJUSTED_QC,POSITION_QC,species"
    )
    t0 = f"{START_DATE.isoformat()}T00:00:00Z"
    t1 = f"{END_DATE.isoformat()}T23:59:59Z"
    query = (
        f"{vars_str}"
        f"&time>={t0}&time<={t1}"
        f"&latitude>={LAT_MIN}&latitude<={LAT_MAX}"
        f"&longitude>={LON_MIN}&longitude<={LON_MAX}"
        f"&PRES>={PRES_MIN}&PRES<={PRES_MAX}"
    )
    url = MEOP_BASE + "?" + urllib.parse.quote(query, safe=",&=:-TZ.")
    text = _fetch_text(url, timeout=120, retries=3)
    reader = csv.reader(io.StringIO(text))
    header = next(reader, None)
    units = next(reader, None)
    profiles: dict[tuple[str, str, str], dict] = {}
    raw_rows = 0
    qc_passed_rows = 0

    if header and units:
        col = {name: i for i, name in enumerate(header)}
        for row in reader:
            if len(row) < len(header):
                continue
            raw_rows += 1
            if not _qc_ok(row[col["POSITION_QC"]]):
                continue
            pres = _to_float(row[col["PRES_ADJUSTED"]]) if _qc_ok(row[col["PRES_ADJUSTED_QC"]]) else np.nan
            if np.isnan(pres) and _qc_ok(row[col["PRES_QC"]]):
                pres = _to_float(row[col["PRES"]])
            temp = _to_float(row[col["TEMP_ADJUSTED"]]) if _qc_ok(row[col["TEMP_ADJUSTED_QC"]]) else np.nan
            if np.isnan(temp) and _qc_ok(row[col["TEMP_QC"]]):
                temp = _to_float(row[col["TEMP"]])
            psal = _to_float(row[col["PSAL_ADJUSTED"]]) if _qc_ok(row[col["PSAL_ADJUSTED_QC"]]) else np.nan
            if np.isnan(psal) and _qc_ok(row[col["PSAL_QC"]]):
                psal = _to_float(row[col["PSAL"]])

            lat = _to_float(row[col["latitude"]])
            lon = _to_float(row[col["longitude"]])
            if np.isnan(pres) or np.isnan(temp) or np.isnan(lat) or np.isnan(lon):
                continue
            if not (0.0 <= pres <= 10.0 and -2.0 <= temp <= 35.0):
                continue
            if not np.isnan(psal) and not (30.0 <= psal <= 40.0):
                psal = np.nan

            qc_passed_rows += 1
            plat = row[col["PLATFORM_NUMBER"]].strip()
            cyc = row[col["CYCLE_NUMBER"]].strip()
            tstr = row[col["time"]].strip()
            dstr = tstr[:10]
            key = (plat, cyc, dstr)
            rec = profiles.get(key)
            if rec is None:
                rec = {
                    "platform": plat,
                    "cycle": cyc,
                    "date": dstr,
                    "lat": lat,
                    "lon": lon,
                    "species": row[col["species"]].strip(),
                    "pres_list": [],
                    "temp_list": [],
                    "psal_list": [],
                }
                profiles[key] = rec
            rec["pres_list"].append(pres)
            rec["temp_list"].append(temp)
            rec["psal_list"].append(psal)

    keys = sorted(profiles.keys(), key=lambda k: (profiles[k]["date"], k[0], k[1]))
    n = len(keys)
    platforms = np.empty(n, dtype="<U24")
    dates = np.empty(n, dtype="<U10")
    species = np.empty(n, dtype="<U32")
    lats = np.empty(n, dtype=np.float64)
    lons = np.empty(n, dtype=np.float64)
    pres_shallow = np.empty(n, dtype=np.float64)
    temp_shallow = np.empty(n, dtype=np.float64)
    psal_shallow = np.empty(n, dtype=np.float64)

    for i, k in enumerate(keys):
        rec = profiles[k]
        p_arr = np.asarray(rec["pres_list"], dtype=np.float64)
        t_arr = np.asarray(rec["temp_list"], dtype=np.float64)
        s_arr = np.asarray(rec["psal_list"], dtype=np.float64)
        j = int(np.argmin(p_arr))
        platforms[i] = rec["platform"]
        dates[i] = rec["date"]
        species[i] = rec["species"]
        lats[i] = rec["lat"]
        lons[i] = rec["lon"]
        pres_shallow[i] = p_arr[j]
        temp_shallow[i] = t_arr[j]
        valid_s = np.where(np.isfinite(s_arr))[0]
        psal_shallow[i] = s_arr[valid_s[int(np.argmin(p_arr[valid_s]))]] if valid_s.size > 0 else np.nan

    out_path = out_dir / "meop_sio_20140308_20150729.npz"
    np.savez_compressed(
        out_path,
        platform=platforms,
        date=dates,
        species=species,
        lat=lats,
        lon=lons,
        pres_shallow=pres_shallow,
        temp_shallow=temp_shallow,
        psal_shallow=psal_shallow,
    )
    meta = {
        "source": MEOP_BASE,
        "raw_rows": raw_rows,
        "qc_passed_rows": qc_passed_rows,
        "n_profiles": n,
        "n_unique_platforms": int(len(np.unique(platforms))) if n else 0,
        "n_valid_salinity": int(np.sum(np.isfinite(psal_shallow))),
        "date_min": str(dates[0]) if n else None,
        "date_max": str(dates[-1]) if n else None,
        "file": str(out_path),
    }
    return meta


if __name__ == "__main__":
    data_raw = Path(__file__).resolve().parent.parent / "data" / "raw"
    print("Fetching 2014-2015 SIO Argo GDAC profiles...", flush=True)
    argo_meta = fetch_argo(data_raw)
    print("Fetching 2014-2015 SIO MEOP Seal CTD profiles...", flush=True)
    meop_meta = fetch_meop(data_raw)
    summary = {"argo": argo_meta, "meop": meop_meta}
    meta_path = data_raw / "fetch_metadata.json"
    meta_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))
