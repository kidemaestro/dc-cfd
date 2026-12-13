#!/usr/bin/env python3
"""Download the typical-year hourly weather files (TMYx 2011-2025) used by gulf_hours.py.

Source: https://climate.onebuilding.org (derived from NOAA ISD station records and ERA5).
Add a line to FILES for any other city listed on that site.
"""
import io
import sys
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

BASE = "https://climate.onebuilding.org/WMO_Region_2_Asia/"
FILES = [
    "ARE_United_Arab_Emirates/ARE_DU_Dubai.Intl.AP.411940_TMYx.2011-2025.zip",
    "ARE_United_Arab_Emirates/ARE_AZ_Abu.Dhabi.Intl.AP.412170_TMYx.2011-2025.zip",
    "SAU_Saudi_Arabia/RI_Riyadh/SAU_RI_Riyadh-Khalid.Intl.AP.404370_TMYx.2011-2025.zip",
    "SAU_Saudi_Arabia/MK_Makkah/SAU_MK_Jeddah-Abdulaziz.Intl.AP.410240_TMYx.2011-2025.zip",
    "SAU_Saudi_Arabia/SH_Ash_Sharqiyah/SAU_SH_Dammam-Fahad.Intl.AP.404150_TMYx.2011-2025.zip",
    "QAT_Qatar/QAT_DA_Doha.Intl.AP.411700_TMYx.2011-2025.zip",
    "KWT_Kuwait/FA_Al_Farwaniyah/KWT_FA_Kuwait.Intl.AP.405820_TMYx.2011-2025.zip",
    "OMN_Oman/MA_Muscat/OMN_MA_Muscat.Intl.AP.412560_TMYx.2011-2025.zip",
    "BHR_Bahrain/BHR_MU_Bahrain.Intl.AP.411500_TMYx.2011-2025.zip",
]

def fetch(url, tries=4):
    """The file's bytes. The site limits how fast it is asked (HTTP 429): wait and ask again."""
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError) as e:
            code = getattr(e, "code", None)
            if k == tries - 1 or (code is not None and code != 429 and code < 500):
                raise
            wait = 15 * 2 ** k
            print(f"  {code or type(e).__name__}: waiting {wait} s before asking again")
            time.sleep(wait)


def main():
    out = Path(__file__).resolve().parent / "weather"
    out.mkdir(exist_ok=True)
    failed = []
    for f in FILES:
        name = f.split("/")[-1].replace(".zip", ".epw")
        if (out / name).exists():
            print("have", name)
            continue
        try:
            z = zipfile.ZipFile(io.BytesIO(fetch(BASE + f)))
            z.extract(name, out)
            print("downloaded", name)
        except Exception as e:                         # one failed file does not stop the others
            print(f"NOT downloaded {name}: {type(e).__name__}: {e}")
            failed.append(name)
        time.sleep(2)                                  # one file at a time, gently
    if failed:
        sys.exit(f"{len(failed)} file(s) not downloaded. Run this again later: files already downloaded are kept.")


if __name__ == "__main__":
    main()
