"""Minimal rate-limited NCBI E-utilities / Datasets client (stdlib only)."""
import time, urllib.request, urllib.parse, json, sys

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "zoopath_refs"
_last = [0.0]
MIN_INTERVAL = 0.5  # <3 req/s

def _wait():
    dt = time.time() - _last[0]
    if dt < MIN_INTERVAL:
        time.sleep(MIN_INTERVAL - dt)
    _last[0] = time.time()

def get(url, data=None, tries=4):
    for i in range(tries):
        _wait()
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": TOOL})
            with urllib.request.urlopen(req, timeout=180) as r:
                return r.read()
        except Exception as e:
            print(f"  retry {i+1} {url[:120]} : {e}", file=sys.stderr)
            time.sleep(2 * (i + 1))
    raise RuntimeError("failed: " + url)

def eutil(name, **params):
    params["tool"] = TOOL
    data = urllib.parse.urlencode(params).encode()
    return get(BASE + name + ".fcgi", data=data)

def esearch(db, term, retmax=10000):
    j = json.loads(eutil("esearch", db=db, term=term, retmax=retmax, retmode="json"))
    r = j["esearchresult"]
    return int(r.get("count", 0)), r.get("idlist", []), r.get("querytranslation", "")

def efetch(db, ids, rettype, retmode="text", batch=200):
    out = []
    ids = list(ids)
    for i in range(0, len(ids), batch):
        out.append(eutil("efetch", db=db, id=",".join(ids[i:i+batch]), rettype=rettype, retmode=retmode).decode())
    return "".join(out)

def datasets(path):
    return json.loads(get("https://api.ncbi.nlm.nih.gov/datasets/v2/" + path))
