"""00 - Download public inputs: Ember yearly electricity data and World Bank WDI indicators.
Run: python -I code/00_download.py <paper_dir>"""
import json
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
RAW = ROOT / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)

EMBER = "https://files.ember-energy.org/public-downloads/generation/outputs/release_generation_yearly_global.csv"
WDI = {
    "NY.GDP.MKTP.KD.ZG": "gdp_growth",
    "NY.GDP.PCAP.PP.KD": "gdppc_ppp",
    "SP.POP.TOTL": "population",
}


def get(url, tries=4):
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:  # network hiccup
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))


def main():
    f = RAW / "ember_yearly.csv"
    if not f.exists():
        f.write_bytes(get(EMBER))
    frames = []
    for code, name in WDI.items():
        url = f"https://api.worldbank.org/v2/country/all/indicator/{code}?format=json&per_page=20000&date=1995:2025"
        js = json.loads(get(url))
        rows = [dict(iso3=r["countryiso3code"], year=int(r["date"]), var=name, value=r["value"])
                for r in js[1] if r["countryiso3code"]]
        frames.append(pd.DataFrame(rows))
        time.sleep(1)
    wdi = pd.concat(frames).pivot_table(index=["iso3", "year"], columns="var", values="value").reset_index()
    wdi.to_csv(RAW / "wdi.csv", index=False)
    js = json.loads(get("https://api.worldbank.org/v2/country?format=json&per_page=400"))
    meta = pd.DataFrame([dict(iso3=r["id"], wb_name=r["name"], income=r["incomeLevel"]["value"],
                              region=r["region"]["value"]) for r in js[1]])
    meta = meta[meta["region"] != "Aggregates"]
    meta.to_csv(RAW / "wdi_meta.csv", index=False)
    print("WDI", wdi.shape, "meta", meta.shape, "ember", f.stat().st_size)


if __name__ == "__main__":
    main()
