#!/usr/bin/env python3
"""Rewrite author, volume, number, pages and DOI of the named entries of submission/bibliography.bib from doi2bib (DOI registry), and check
the authors against PubMed. Entries keep their key, title, journal and layout. Without KEY[=NEW_DOI] it only checks every cited entry.
Lists longer than 100 authors are cut to the first 20 plus "others"; an entry that already ends in "others" keeps its number of authors.
usage: bib_from_doi.py [KEY[=NEW_DOI] ...]      needs doi2bib 0.4.0, curl and network"""
import json, re, subprocess, sys, time, unicodedata, xml.etree.ElementTree as ET
BIB, TEX = "submission/bibliography.bib", "submission/paper.tex"; EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr)
def run(c, start=""):  # start: first characters of a valid answer (the servers sometimes answer with an error page)
    for t in range(5):
        r = subprocess.run(c, capture_output=True, text=True, timeout=60); time.sleep(0.4 + t)
        if r.returncode == 0 and r.stdout.strip() and r.stdout.strip().startswith(start): return r.stdout
    sys.exit(f"FATAL no answer from {c}: {r.stderr[-300:]}")
norm = lambda s: re.sub(r"[^a-z]", "", "".join(c for c in unicodedata.normalize("NFKD", re.sub(r"\\[a-zA-Z]+\s*|\\.", "", s).replace("ø", "o").replace("ł", "l")) if not unicodedata.combining(c)).lower())
def field(b, f):  # (start, end) of the value inside its braces
    m = re.search(rf"(?im)^\s*{f}\s*=\s*\{{", b)
    if not m: return None
    d, j = 1, m.end()
    while d: d += (b[j] == "{") - (b[j] == "}"); j += 1
    return m.end(), j - 1
get = lambda b, f: b[slice(*field(b, f))] if field(b, f) else None
def put(b, f, v):
    s = field(b, f)
    if s: return b[:s[0]] + v + b[s[1]:]
    log(f"  no field {f} in the entry, not added"); return b
def latex(s):
    for a, c in (("\u0301", "'"), ("\u0300", "`"), ("\u0308", '"'), ("\u0303", "~"), ("\u0302", "^"), ("\u0327", "c")): s = re.sub(rf"(\w){a}", rf"{{\\{c}{{\1}}}}", unicodedata.normalize("NFD", s.replace("’", "'").replace("‐", "-")))
    if not s.isascii(): sys.exit(f"FATAL character without a LaTeX form in {s}")
    return s
split = lambda s: [re.sub(r"\s+", " ", a).strip() for a in re.split(r"\s+and\s+", s.strip())]
last = lambda a: norm(a) if a.startswith("{") or "," not in a else norm(a.split(",")[0])
def pubmed(doi):
    ids = [i for i in json.loads(run(["curl", "-sL", f"{EU}esearch.fcgi?db=pubmed&retmode=json&term={doi.replace('(', '%28').replace(')', '%29')}%5Bdoi%5D"], "{"))["esearchresult"]["idlist"]]
    if len(ids) != 1: return None, None
    x = ET.fromstring(run(["curl", "-sL", f"{EU}efetch.fcgi?db=pubmed&retmode=xml&id={ids[0]}"], "<?xml"))
    return ids[0], [a.findtext("LastName") or "{" + a.findtext("CollectiveName").strip() + "}" for a in x.findall(".//PubmedArticle/MedlineCitation/Article/AuthorList/Author")]
def registry(doi, strict=True):
    b = re.sub(r",\s*(\w+)\s*=\s*\{", r",\n\1={", run(["doi2bib", doi], "@")); r = {f: get(b, f) for f in ("author", "volume", "number", "pages", "year", "title")}
    if strict and not (r["author"] and r["title"]): sys.exit(f"FATAL doi2bib gives no author or title for {doi}: {b[:200]}")
    return r
bib = open(BIB).read()
def entry(k):
    m = re.search(rf"@\w+\{{\s*{re.escape(k)}\s*,", bib); d, j = 1, bib.index("{", m.start()) + 1
    while d: d += (bib[j] == "{") - (bib[j] == "}"); j += 1
    return m.start(), j
for arg in sys.argv[1:]:
    k, _, new = arg.partition("="); s, e = entry(k); b = bib[s:e]; doi = new or get(b, "doi"); r = registry(doi); pid, pm = pubmed(doi); old = split(get(b, "author")); au = split(r["author"])
    if norm(r["title"]) != norm(get(b, "title")): sys.exit(f"FATAL {k}: the title of {doi} differs: {r['title']}")
    if pm:
        if len(au) == 1 and len(pm) > 1 and [last(a) for a in old] == [norm(p) for p in pm]: log(f"{k}: the registry lists 1 author, PubMed {len(pm)}, equal to the entry: authors kept"); au = old
        for i, p in enumerate(pm):
            if p.startswith("{") and (i >= len(au) or last(au[i]) != norm(p)): au.insert(i, p); log(f"{k}: group author {p} added at place {i + 1} from PubMed")
        if [last(a) for a in au] != [norm(p) for p in pm]: sys.exit(f"FATAL {k}: registry and PubMed authors differ: {[(a, p) for a, p in zip(au, pm) if last(a) != norm(p)][:5]}, {len(au)} against {len(pm)}")
    n = len(au); keep = len(old) - 1 if old[-1] == "others" else 20 if n > 100 else n; au = au[:keep] + (["others"] if keep < n else [])
    b = put(b, "author", " and ".join(latex(a) for a in au))
    if new: b = put(b, "doi", new)
    for f in ("volume", "number", "pages"):
        if r[f] and get(b, f): b = put(b, f, re.sub("[–-]+", "--", r[f]))
    if pid and get(b, "pmid"): b = put(b, "pmid", pid)
    log(f"{k}: {len(old)} -> {len(au)} authors listed of {n}, PubMed {pid} ({len(pm) if pm else 'no record'})"); bib = bib[:s] + b + bib[e:]
if sys.argv[1:]: open(BIB, "w").write(bib); sys.exit(0)
def check(k):
    b = bib[slice(*entry(k))]; doi = (get(b, "doi") or "").replace("\\", ""); p = []
    if not doi: return k, None
    r = registry(doi, False); pid, pm = pubmed(doi); raw = split(get(b, "author")); cut = raw[-1] == "others"; raw = raw[:-1] if cut else raw; reg = split(r["author"] or "")
    if not r["title"] and pid: r["title"] = json.loads(run(["curl", "-sL", f"{EU}esummary.fcgi?db=pubmed&retmode=json&id={pid}"], "{"))["result"][pid]["title"]; log(f"{k}: the registry has no title, PubMed used")
    full = lambda v: ["".join(norm(y) for y in reversed(a.split(","))) if not a.startswith("{") else norm(a) for a in v]  # "Serra Mari, Rebecca" equals "Mari, Rebecca Serra"
    same = lambda x, y: x == (y[:len(x)] if cut else y); au = [last(a) for a in raw]
    group = len(raw) == 1 and raw[0].startswith("{") and pm and norm(pm[0]) == norm(raw[0]).removeprefix("the")
    if not (group or pm and same(au, [norm(x) for x in pm]) or same(au, [last(a) for a in reg]) or same(full(raw), full(reg))): p.append("authors")
    if not r["title"] or norm(re.sub(r"<[^>]+>|&\w+;", "", r["title"])) != norm(get(b, "title")): p.append(f"title {r['title']}")
    return k, p + [f"{f} {get(b, f)} against {r[f]}" for f in ("volume", "number", "pages", "year") if r[f] and get(b, f) and re.sub("[–-]+", "-", r[f]) != re.sub("-+", "-", get(b, f))]
tex = re.sub(r"(?<!\\)%.*", "", open(TEX).read()); keys = sorted({x.strip() for m in re.findall(r"\\cite[a-z]*(?:\[[^\]]*\])*\{([^}]*)\}", tex) for x in m.split(",")})
res = [check(k) for k in keys]  # one at a time: doi.org refuses parallel requests
for k, p in res:
    if p: print(f"{k}\t{', '.join(p)}")
print(f"{len(res)} cited entries: {sum(p == [] for _, p in res)} equal, {sum(bool(p) for _, p in res)} differ, {sum(p is None for _, p in res)} without a DOI ({', '.join(k for k, p in res if p is None)})")
