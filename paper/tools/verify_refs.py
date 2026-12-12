#!/usr/bin/env python3
"""Fetch every reference of the paper from PubMed (eutils) or Crossref and write
paper/refs.bib and paper/refs_verified.tsv.

The BibTeX fields are copied from the database records, not typed by hand.
Run from the repository root:  python3 paper/tools/verify_refs.py
"""
import datetime
import json
import re
import sys
import time
import urllib.parse
import urllib.request

# key -> ("pmid", PMID) or ("doi", DOI). Reason for each entry is in the comment.
REFS = [
    ("li2025miniquant", "pmid", "40461779"),       # miniQuant, K-value
    ("zhang2026condition", "pmid", "41894166"),    # condition number of gene-specific random matrix
    ("du2012iqseq", "pmid", "22238592"),           # IQSeq, Fisher information across read types
    ("salzman2011statistical", "pmid", "24307754"),  # Fisher information for RNA-seq designs
    ("apostolides2024mpaqt", "pmid", "39026819"),  # bioRxiv
    ("talukder2025joli", "pmid", "42146486"),      # bioRxiv
    ("weilguny2023bossruns", "pmid", "36593407"),
    ("debruyne2025adaptive", "pmid", "41068925"),
    ("wang2024direct", "pmid", "38212309"),
    ("naarmann2023adaptive", "pmid", "37673469"),
    ("zhang2024profit", "pmid", "39443694"),
    ("wang2023tequila", "pmid", "37553321"),
    ("chen2025sgnex", "pmid", "40082608"),
    ("lapka2026adaptive", "pmid", "43052478"),
    ("pardo2024lrgasp", "pmid", "38849569"),
    ("hardwick2016sequins", "pmid", "27502218"),
    ("zare2025oarfish", "pmid", "40662837"),
    ("loving2025lrkallisto", "pmid", "41325434"),
    ("patro2017salmon", "pmid", "28263959"),
    ("mudge2025gencode", "pmid", "39565199"),
    ("zerbino2018ensembl", "pmid", "29155950"),
    ("vandervaart1998asymptotic", "doi", "10.1017/CBO9780511802256"),
    ("gill1995vantrees", "doi", "10.2307/3318681"),
    ("howard1966information", "doi", "10.1109/TSSC.1966.300074"),
    ("frazier2008knowledge", "doi", "10.1137/070693424"),
    ("dinkelbach1967nonlinear", "doi", "10.1287/mnsc.13.7.492"),
    ("chow1963optimal", "doi", "10.1007/BF00535296"),
    ("karp1972reducibility", "doi", "10.1007/978-1-4684-2001-2_9"),
    ("ibarra1975fast", "doi", "10.1145/321906.321909"),
    ("huh2025assortment", "doi", "10.1016/j.orl.2024.107238"),  # NP-hardness, 1/2 rule and FPTAS via a series of knapsacks
    ("nemhauser1978analysis", "doi", "10.1007/BF01588971"),
    ("varadhan2008squarem", "doi", "10.1111/j.1467-9469.2007.00585.x"),
    ("dempster1977em", "doi", "10.1111/j.2517-6161.1977.tb01600.x"),
]

UA = {"User-Agent": "voilr-refcheck/1.0"}


def get_json(url):
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=30) as r:
                return json.load(r)
        except Exception as e:  # network retry
            err = e
            time.sleep(2 ** attempt)
    raise RuntimeError(f"{url}: {err}")


def tex_escape(s):
    s = re.sub(r"<[^>]+>", "", s)  # drop markup such as <i>
    s = re.sub(r"\s+", " ", s).strip()
    rep = {"&": r"\&", "%": r"\%", "_": r"\_", "#": r"\#"}
    for a, b in rep.items():
        s = s.replace(a, b)
    s = s.replace("—", "--").replace("–", "--")
    # Crossref serves one journal title with a broken umlaut (U+FFFD); repair that known case only
    s = s.replace("Zeitschrift f�r", 'Zeitschrift f{\\"u}r')
    return s


# Proper names that the journal style would lowercase. Each is a whole word in a title.
PROPER = ["Bayes", "Bayesian", "Cramér-Rao", "van Trees", "Nanopore"]

# Last pages that the database record leaves out. Crossref gives only the first page (59) for this article; the
# range 59--79 is from the publisher record (Project Euclid, Bernoulli 1(1-2), euclid.bj/1186078362), checked
# 2026-12-11.
LAST_PAGE = {"gill1995vantrees": "79"}


def expand_pages(p):
    """Medline abbreviates page ranges (792-8). Write them out (792--798)."""
    m = re.fullmatch(r"(\d+)--(\d+)", p)
    if m and len(m.group(2)) < len(m.group(1)):
        a, b = m.group(1), m.group(2)
        return f"{a}--{a[:len(a) - len(b)]}{b}"
    return p


# Notes printed after a reference. A preprint with several versions names the version cited.
NOTES = {
    # bioRxiv version 2 (30 Sep 2026) has a new title and more authors; PubMed records version 1.
    "apostolides2024mpaqt": "Version 1, posted 13 July 2024",
}


def protect(title):
    # keep capitals of acronyms and of words with inner capitals (miniQuant, RNA-Seq)
    title = re.sub(r"\b([A-Za-z]*[A-Z][A-Za-z0-9]*[A-Z0-9][A-Za-z0-9-]*)\b", r"{\1}", title)
    title = re.sub(r"(?<![{\w])([a-z]+[A-Z][A-Za-z0-9-]*)\b", r"{\1}", title)
    for name in PROPER:
        title = re.sub(r"(?<![{\w])" + re.escape(name) + r"(?![\w}])", "{" + name + "}", title)
    # keep the capital of the first word after a colon
    return re.sub(r"(: )([A-Z][a-z]*)\b", r"\1{\2}", title)


def pubmed(pmid):
    d = get_json("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id=" + pmid)
    r = d["result"][pmid]
    doi = ""
    for a in r.get("articleids", []):
        if a["idtype"] == "doi":
            doi = a["value"]
    # Keep collective authors (for example "SG-NEx consortium") in their PubMed position.
    authors = [a["name"] for a in r.get("authors", []) if a.get("authtype") in ("Author", "CollectiveName")]
    collective = {a["name"] for a in r.get("authors", []) if a.get("authtype") == "CollectiveName"}
    # PubMed names are "Surname Initials"
    bib_auth = []
    for a in authors:
        parts = a.split(" ")
        if a in collective:
            bib_auth.append("{" + a + "}")
        elif len(parts) >= 2 and parts[-1].isupper():
            bib_auth.append(f"{' '.join(parts[:-1])}, {' '.join(parts[-1])}")
        else:
            bib_auth.append("{" + a + "}")
    year = (r.get("pubdate") or r.get("epubdate") or "")[:4]
    title = r["title"].rstrip(".")
    fields = {
        "author": " and ".join(bib_auth),
        "title": protect(tex_escape(title)),
        "journal": tex_escape(r.get("source") or r.get("fulljournalname", "")),
        "year": year,
        "volume": tex_escape(r.get("volume", "")),
        "number": tex_escape(r.get("issue", "")),
        "pages": r.get("pages", "").replace("-", "--"),
        "doi": doi,
        "pmid": pmid,
    }
    return "article", fields, title, doi, pmid


def crossref(doi):
    m = get_json("https://api.crossref.org/works/" + urllib.parse.quote(doi))["message"]
    title = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", m["title"][0])).strip()
    auth = []
    for a in m.get("author", []):
        if "family" in a:
            fam, giv = a["family"], a.get("given", "")
            if fam.isupper() and giv.isupper():  # some records give names in capitals only
                fam, giv = fam.title(), giv.title()
            m_part = re.search(r"\s((?:van|von|de|der|den)(?:\s(?:van|von|de|der|den))*)$", giv)
            if m_part:  # nobiliary particle given as part of the first name
                fam, giv = m_part.group(1) + " " + fam, giv[: m_part.start()]
            auth.append(f"{fam}, {giv}".strip(", "))
    if not auth and m.get("editor"):
        auth = []
    year = str(m.get("issued", {}).get("date-parts", [[""]])[0][0])
    typ = m.get("type", "")
    fields = {"author": " and ".join(auth), "title": protect(tex_escape(title)), "year": year, "doi": m["DOI"]}
    if typ == "journal-article":
        entry = "article"
        fields["journal"] = tex_escape(m.get("container-title", [""])[0])
        fields["volume"] = m.get("volume", "")
        fields["number"] = m.get("issue", "")
        fields["pages"] = (m.get("page") or m.get("article-number", "")).replace("-", "--")
    elif typ == "book-chapter":
        entry = "incollection"
        fields["booktitle"] = tex_escape(m.get("container-title", [""])[0])
        fields["publisher"] = tex_escape(m.get("publisher", ""))
        fields["pages"] = m.get("page", "").replace("-", "--")
    else:
        entry = "book"
        fields["publisher"] = tex_escape(m.get("publisher", ""))
    return entry, fields, title, m["DOI"], ""


def main():
    today = datetime.date.today().isoformat()
    bib, rows = [], []
    for key, kind, ident in REFS:
        if kind == "pmid":
            entry, f, title, doi, pmid = pubmed(ident)
            src = "PubMed esummary"
            time.sleep(0.4)
            if doi and (not f.get("pages") or f.get("journal") == "bioRxiv"):
                # PubMed leaves article numbers out, and gives a preprint the year of its record.
                # Take the article number and the posting year from Crossref.
                cm = get_json("https://api.crossref.org/works/" + urllib.parse.quote(doi))["message"]
                if not f.get("pages"):
                    f["pages"] = (cm.get("page") or cm.get("article-number", "")).replace("-", "--")
                if cm.get("type") == "posted-content":
                    f["year"] = str((cm.get("posted") or cm.get("issued"))["date-parts"][0][0])
                    src = "PubMed esummary; Crossref posted date"
        else:
            entry, f, title, doi, pmid = crossref(ident)
            src = "Crossref works"
        if key in NOTES:
            f["note"] = NOTES[key]
        if f.get("pages"):
            f["pages"] = expand_pages(f["pages"])
        if key in LAST_PAGE and f.get("pages") and "--" not in f["pages"]:
            f["pages"] = f["pages"] + "--" + LAST_PAGE[key]
        body = ",\n".join(f"  {k} = {{{v}}}" for k, v in f.items() if v)
        bib.append(f"@{entry}{{{key},\n{body}\n}}\n")
        rows.append([key, pmid, doi, title, f.get("year", ""), src, today])
        print(key, "|", title[:70], file=sys.stderr)
    with open("paper/refs.bib", "w") as fh:
        fh.write("% Generated by paper/tools/verify_refs.py from PubMed and Crossref records.\n")
        fh.write("% Do not edit by hand; change REFS in the script and run it again.\n\n")
        fh.write("\n".join(bib))
    with open("paper/refs_verified.tsv", "w") as fh:
        fh.write("key\tpmid\tdoi\ttitle_from_database\tyear\tdatabase\tcheck_date\n")
        for r in rows:
            fh.write("\t".join(str(x).replace("\t", " ") for x in r) + "\n")


if __name__ == "__main__":
    main()
