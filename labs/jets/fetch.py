"""Download MOJAVE 15 GHz visibilities (.uvf) and CLEAN maps (.icn.fits.gz) for one source.

Sequential, with a pause, plain client name. Files land in data/<source>/ and are only ever
parsed with astropy. Usage: python -I fetch.py [2200+420]
"""
import os, re, sys, time, urllib.request

SRC = sys.argv[1] if len(sys.argv) > 1 else "2200+420"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data", SRC)
UA = {"User-Agent": "jets-lab-script/0.1 (python-urllib)"}
PAGE = f"https://www.cv.nrao.edu/MOJAVE/sourcepages/{SRC}.shtml"


def get(url):
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
        return r.read()


def main():
    os.makedirs(OUT, exist_ok=True)
    html = get(PAGE).decode("latin-1")
    pat = re.escape(SRC) + r"\.u\.(\d{4}_\d{2}_\d{2})\.(uvf|icn\.fits\.gz)"
    urls = sorted(set(m.group(0) for m in re.finditer(r'https?://www\.cv\.nrao\.edu/2cmVLBA/data/' + re.escape(SRC) + r"/\d{4}_\d{2}_\d{2}/" + pat, html)))
    print(len(urls), "files listed")
    for i, url in enumerate(urls):
        name = os.path.basename(url)
        assert re.fullmatch(pat, name), name  # never trust a path from the page
        dst = os.path.join(OUT, name)
        if os.path.exists(dst) and os.path.getsize(dst) > 0:
            continue
        for attempt in range(3):
            try:
                blob = get(url.replace("http://", "https://"))
                break
            except Exception as e:  # noqa: BLE001
                print("retry", name, e)
                time.sleep(5)
        else:
            print("FAILED", name)
            continue
        with open(dst + ".part", "wb") as f:
            f.write(blob)
        os.replace(dst + ".part", dst)
        if i % 20 == 0:
            print(i, name, len(blob), flush=True)
        time.sleep(0.3)
    print("done")


if __name__ == "__main__":
    main()
