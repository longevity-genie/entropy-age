# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Fetch the literature of run 01 and turn it into markdown papers for the theorizer.

Full text comes from Europe PMC's open-access XML (fullTextXML), or NCBI's PMC efetch when
Europe PMC has none; papers with no open full text get their PubMed abstract only, and their
markdown says so. Run from this directory:  uv run --script fetch_literature.py [--fetch]
Without --fetch it only converts the XML already in literature/xml/.
"""

import json
import re
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
XML = HERE / "literature" / "xml"
OUT = HERE / "literature" / "md"

# key: (pmid, pmcid or None, short citation)
PAPERS = {
    "teschendorff2013_thrift": ("23918660", "PMC3782071", "Teschendorff, West & Beck 2013, Hum Mol Genet"),
    "west2013_connectivity": ("23940324", "PMC3761591", "West, Widschwendter & Teschendorff 2013, PNAS"),
    "day2013_tissue_drift": ("24034465", "PMC4053985", "Day et al. 2013, Genome Biol"),
    "slieker2016_variability": ("27654999", "PMC5032245", "Slieker et al. 2016, Genome Biol"),
    "endicott2022_replitali": ("36347867", "PMC9643452", "Endicott et al. 2022, Nat Commun"),
    "vaidya2023_entropy_division": ("36797759", "PMC9933260", "Vaidya et al. 2023, Genome Biol"),
    "tong2024_stochastic_clocks": ("38724732", "PMC11186785", "Tong et al. 2024, Nat Aging"),
    "meyer2024_stochastic_variation": ("38724736", "PMC11186771", "Meyer & Schumacher 2024, Nat Aging"),
    "hollmann2020_clonal_culture": ("32138773", "PMC7059393", "Hollmann et al. 2020, Stem Cell Res Ther"),
    "seeboth2020_outliers": ("32216821", "PMC7098133", "Seeboth et al. 2020, Clin Epigenetics"),
    "yang2016_epitoc": ("27716309", "PMC5046977", "Yang et al. 2016, Genome Biol"),
    "zhou2018_solo_wcgw": ("29610480", "PMC5893360", "Zhou, Dinh et al. 2018, Nat Genet"),
    "teschendorff2020_epitoc2": ("32580750", "PMC7315560", "Teschendorff 2020, Genome Med"),
    "teschendorff2010_polycomb": ("20219944", "PMC2847747", "Teschendorff et al. 2010, Genome Res"),
    "jenkinson2017_entropy": ("28346445", "PMC5565269", "Jenkinson et al. 2017, Nat Genet"),
    "krepelova2025_tet_iron": ("41299091", "PMC12705458", "Krepelova et al. 2025, Nat Aging"),
    "nachun2021_chip_clocks": ("34050697", "PMC8208788", "Nachun et al. 2021, Aging Cell"),
    "landan2012_epipolymorphism": ("23064413", None, "Landan et al. 2012, Nat Genet"),
    "crofts2026_scarlet": ("42156953", None, "Crofts et al. 2026, Nat Aging"),
}


def get(url: str) -> bytes:
    try:
        with urllib.request.urlopen(url, timeout=120) as r:
            return r.read()
    except OSError as err:  # HTTPError for papers a service holds no full text of
        print("  no answer:", url, err)
        return b""


def fetch() -> None:
    XML.mkdir(parents=True, exist_ok=True)
    for key, (pmid, pmc, _) in PAPERS.items():
        path = XML / f"{key}.xml"
        if path.exists() and path.stat().st_size > 2000:
            continue
        data = b""
        if pmc:
            data = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML")
            if len(data) < 2000:
                data = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmc[3:]}")
        if len(data) < 2000 or b"<body" not in data:
            data = get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={pmid}&retmode=xml")
        path.write_bytes(data)
        time.sleep(1)


def text(el) -> str:
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


EMAIL = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


def convert(key: str, pmid: str, cite: str) -> str:
    root = ET.parse(XML / f"{key}.xml").getroot()
    title_el = root.find(".//article-title") if root.find(".//article-title") is not None else root.find(".//ArticleTitle")
    title = text(title_el) if title_el is not None else cite
    body = root.find(".//body")
    lines = [f"# {title}", "", f"*{cite}. PMID {pmid}.*", ""]
    abstract = root.find(".//abstract")
    if abstract is None:
        abstract = root.find(".//Abstract")
    if body is None:
        lines += ["**Abstract only: no open-access full text was available for this paper.**", ""]
    if abstract is not None:
        lines += ["## Abstract", "", text(abstract), ""]
    if body is not None:
        for sec in body.iter("sec"):
            t = sec.find("title")
            if t is not None:
                lines += [f"## {text(t)}", ""]
            for p in sec.findall("p"):
                lines += [text(p), ""]
    return EMAIL.sub("[email removed]", "\n".join(lines))


def main() -> None:
    if "--fetch" in sys.argv:
        fetch()
    OUT.mkdir(parents=True, exist_ok=True)
    index = {}
    for key, (pmid, pmc, cite) in PAPERS.items():
        md = convert(key, pmid, cite)
        (OUT / f"{key}.md").write_text(md)
        index[key] = {"pmid": pmid, "pmcid": pmc, "citation": cite, "full_text": "## Abstract only" not in md and "Abstract only" not in md, "chars": len(md)}
    (HERE / "literature" / "index.json").write_text(json.dumps(index, indent=1))
    for k, v in index.items():
        print(k, v["full_text"], v["chars"])


if __name__ == "__main__":
    main()
