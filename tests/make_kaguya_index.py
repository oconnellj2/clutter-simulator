"""List where each Kaguya observation starts and stops, in src/archives/kaguya.csv.

JAXA's index files only have times. The positions are in the labels, one small file per observation. The
mission has ended, so the list does not change. Run with: uv run tests/make_kaguya_index.py
"""

import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3 import Retry

ARCHIVE = "https://data.darts.isas.jaxa.jp/pub/pds3/sln-l-lrs-5-sndr-ss-high-v2.0"
OUTPUT = Path(__file__).parents[1] / "src" / "archives" / "kaguya.csv"
KEYS = ("START_SUB_SPACECRAFT_LATITUDE", "STOP_SUB_SPACECRAFT_LATITUDE")
KEYS += ("START_SUB_SPACECRAFT_LONGITUDE", "STOP_SUB_SPACECRAFT_LONGITUDE")

session = requests.Session()
session.mount("https://", HTTPAdapter(max_retries=Retry(total=5, backoff_factor=2, status_forcelist=(503,))))
session.headers["User-Agent"] = "simc"


def get(path):
    reply = session.get(f"{ARCHIVE}/{path}", timeout=60)
    reply.raise_for_status()
    return reply.text


def observations(day):
    return sorted(set(re.findall(r"LRS_SWH_RV20_\d{14}", get(f"{day}/index/index.tab"))))


def row(name):
    label = get(f"{name[13:21]}/data/{name}.lbl")
    found = [re.search(rf"^{key}\s*=\s*(-?[\d.]+)", label, re.MULTILINE) for key in KEYS]
    if not all(found):
        print(f"{name} has no positions", file=sys.stderr)
        return None
    return ",".join((name, *(match[1] for match in found)))


if __name__ == "__main__":
    days = sorted(set(re.findall(r'href="(\d{8})/"', get(""))))
    with ThreadPoolExecutor(4) as pool:
        names = [name for found in pool.map(observations, days) for name in found]
        print(f"{len(names)} observations on {len(days)} days", file=sys.stderr)
        rows = [line for line in pool.map(row, names) if line]
    OUTPUT.parent.mkdir(exist_ok=True)
    header = "id,start_latitude,stop_latitude,start_longitude,stop_longitude"
    OUTPUT.write_text("\n".join((header, *rows)) + "\n")
