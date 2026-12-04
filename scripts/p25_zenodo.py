#!/usr/bin/env python3
"""Zenodo deposit (REST API). Token: ~/.config/zenodo_token (scopes deposit:write, deposit:actions; chmod 600) — never in git.
  python3 scripts/p25_zenodo.py draft     -> creates the draft, sets metadata, reserves the DOI, uploads README + archive + sha256
  python3 scripts/p25_zenodo.py status    -> shows the draft, its reserved DOI and files
  python3 scripts/p25_zenodo.py publish --yes-publish   -> PUBLISHES (irreversible; only after Shavkat's explicit OK)
  RFPTM_REL=v2 python3 scripts/p25_zenodo.py newversion -> opens a NEW VERSION draft of the published v1 record, sets version 2.0, replaces the
                         inherited files with the v2 package (NOT published; publish v2 with RFPTM_REL=v2 ... publish --yes-publish, only after Shavkat's OK)
State: release/zenodo_state.json (v1), release/zenodo_state_<rel>.json (later versions)."""
import json, os, sys, subprocess, urllib.request
B = os.environ.get("RFPTM_BASE", "/home/md/Desktop/Shavkat_PhD/RareFold_PTM"); API = "https://zenodo.org/api"
REL = os.environ.get("RFPTM_REL", "v1")
ST = f"{B}/release/zenodo_state.json" if REL == "v1" else f"{B}/release/zenodo_state_{REL}.json"
TOK = open(os.path.expanduser("~/.config/zenodo_token")).read().strip()
def call(method, url, data=None):
    req = urllib.request.Request(url, method=method, data=json.dumps(data).encode() if data is not None else None,
                                 headers={"Authorization": f"Bearer {TOK}", "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r: return json.loads(r.read() or b"{}")
DESC = """<p>Data and code for the manuscript <em>Confident but misplaced: a model-free ruler for post-translational modification placement by AI structure predictors</em> (S. Qoshimboyev, J. Razzokov).</p>
<p>The package contains the hold-out census of 176 PTM sites (PDB entries released on or after 2025-07-01; 173 analysed), an independent replication set of 61 sites (released 2024-01-02 to 2025-06-30), model inputs and the identical ColabFold MMseqs2 alignments, predictions of RareFold, Boltz-2, Chai-1 and AlphaFold 3 (all five diffusion samples and, for Boltz-2, Chai-1 and AlphaFold 3, four additional seeds, 25 samples per site), per-site result tables (including the matched distal control, electron-density support, atom-level confidence and the five-seed analysis), Supplementary Information with Tables S1–S23, all analysis scripts with the one-line RareFold patch, and the dated decision rules written before each measurement. Model parameters are not included.</p>
<p><strong>AlphaFold 3 outputs</strong> (folders <code>predictions/alphafold3*</code>) are provided under and subject to the AlphaFold 3 Output Terms of Use (https://github.com/google-deepmind/alphafold3/blob/main/OUTPUT_TERMS_OF_USE.md); they are excluded from the CC BY 4.0 licence of this record and may not be used for commercial purposes or to train models. Abramson J. et al., Nature 2024, doi:10.1038/s41586-024-07487-w.</p>
<p>Licence: CC BY 4.0 for data, tables and figures produced by this work; analysis code MIT; AlphaFold 3 outputs as above.</p>"""
META = {"metadata": {
    "upload_type": "dataset", "version": "1.0", "prereserve_doi": True, "access_right": "open", "license": "cc-by-4.0",
    "title": "RareFold_PTM: data and code for 'Confident but misplaced: a model-free ruler for post-translational modification placement by AI structure predictors'",
    "creators": [
        {"name": "Qoshimboyev, Shavkatjon", "orcid": "0009-0002-0291-6912",
         "affiliation": "Institute for Advanced Studies, New Uzbekistan University; Centre for Advanced Technologies, Tashkent"},
        {"name": "Razzokov, Jamoliddin", "orcid": "0000-0002-3098-0797",
         "affiliation": "Institute of Fundamental and Applied Research, National Research University TIIAME, Tashkent; Department of Natural Sciences, Karshi State Technical University; Department of Biotechnology, Tashkent State Technical University"}],
    "description": DESC,
    "keywords": ["post-translational modification", "structure prediction", "benchmark", "AlphaFold 3", "Boltz-2", "Chai-1", "RareFold",
                 "cysteine oxidation", "side-chain placement", "confidence calibration"],
    "related_identifiers": [{"identifier": "10.1038/s41586-024-07487-w", "relation": "references", "scheme": "doi"}]}}
FILES = [f"{B}/release/RareFold_PTM_data_{REL}/README.md", f"{B}/release/RareFold_PTM_data_{REL}.tar.gz", f"{B}/release/RareFold_PTM_data_{REL}.tar.gz.sha256"]
def upload(dep_id, bucket):
    import hashlib
    have = {f["filename"]: f for f in call("GET", f"{API}/deposit/depositions/{dep_id}/files")}
    for f in FILES:
        name = os.path.basename(f); md5 = hashlib.md5()
        with open(f, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""): md5.update(chunk)
        old = have.get(name)
        if old and old["checksum"].replace("md5:", "") == md5.hexdigest(): print("already uploaded", name); continue
        if old: call("DELETE", f"{API}/deposit/depositions/{dep_id}/files/{old['id']}"); print("removed old", name)
        r = subprocess.run(["curl", "-sS", "--fail", "-H", f"Authorization: Bearer {TOK}", "--upload-file", f, f"{bucket}/{name}"], capture_output=True, text=True)
        print(("uploaded " if r.returncode == 0 else "UPLOAD FAILED ") + name, r.stderr[-300:])
cmd = sys.argv[1] if len(sys.argv) > 1 else "status"
if cmd == "draft":
    st = json.load(open(ST)) if os.path.exists(ST) else {}
    d = call("GET", f"{API}/deposit/depositions/{st['id']}") if st.get("id") else call("POST", f"{API}/deposit/depositions", {})
    d = call("PUT", f"{API}/deposit/depositions/{d['id']}", META)
    doi = d["metadata"]["prereserve_doi"]["doi"]; bucket = d["links"]["bucket"]
    json.dump({"id": d["id"], "doi": doi, "html": d["links"]["html"]}, open(ST, "w"), indent=1)
    import hashlib
    have = {f["filename"]: f for f in call("GET", f"{API}/deposit/depositions/{d['id']}/files")}
    for f in FILES:
        name = os.path.basename(f); md5 = hashlib.md5()
        with open(f, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""): md5.update(chunk)
        old = have.get(name)
        if old and old["checksum"].replace("md5:", "") == md5.hexdigest(): print("already uploaded", name); continue
        if old:   # draft only: the old file is replaced by the new version
            call("DELETE", f"{API}/deposit/depositions/{d['id']}/files/{old['id']}"); print("removed old", name)
        r = subprocess.run(["curl", "-sS", "--fail", "-H", f"Authorization: Bearer {TOK}", "--upload-file", f, f"{bucket}/{name}"], capture_output=True, text=True)
        print(("uploaded " if r.returncode == 0 else "UPLOAD FAILED ") + name, r.stderr[-300:])
    print("DRAFT", d["id"], "reserved DOI", doi, d["links"]["html"])
elif cmd == "newversion":   # v2+: published v1 dan yangi versiya DRAFT (publish qilinmaydi)
    assert REL != "v1" and not os.path.exists(ST), f"{ST} bor — draft allaqachon ochilgan (status bilan tekshiring)"
    v1 = json.load(open(f"{B}/release/zenodo_state.json"))
    r = call("POST", f"{API}/deposit/depositions/{v1['id']}/actions/newversion")
    d = call("GET", r["links"]["latest_draft"])
    meta = json.loads(json.dumps(META["metadata"])); meta["version"] = REL.lstrip("v") + ".0"; meta.pop("prereserve_doi", None)
    meta["description"] = DESC.replace("Tables S1–S23", "Tables S1–S27 and Figure S1") + "<p>Version " + REL.lstrip("v") + " (2026-12): corrected unmodified-parent inputs (86 predictions repeated), backbone gate on the scored prediction, census keyed by author chain (three sites excluded, 173 analysed), corrected solvent-accessibility matching and rotamer library, independent replication set (R44-R44b) with Boltz-2, Chai-1 and AlphaFold 3 predictions, post hoc analyses R40-R43, Supporting Information v7 (Tables S1-S27, Figure S1); see README, section Changes from v1.</p>"
    meta["related_identifiers"] = meta["related_identifiers"] + [{"identifier": "10.64898/2026.11.26.769521", "relation": "isSupplementTo", "scheme": "doi"}]
    d = call("PUT", f"{API}/deposit/depositions/{d['id']}", {"metadata": meta})
    for f in call("GET", f"{API}/deposit/depositions/{d['id']}/files"): call("DELETE", f"{API}/deposit/depositions/{d['id']}/files/{f['id']}")
    json.dump({"id": d["id"], "doi": d["metadata"].get("doi", ""), "html": d["links"]["html"], "from": v1["id"]}, open(ST, "w"), indent=1)
    upload(d["id"], d["links"]["bucket"]); print("NEW VERSION DRAFT", d["id"], d["links"]["html"], "(not published)")
elif cmd == "status":
    st = json.load(open(ST)); d = call("GET", f"{API}/deposit/depositions/{st['id']}")
    print(d["state"], "submitted" if d["submitted"] else "not published", st["doi"], d["links"]["html"])
    for f in call("GET", f"{API}/deposit/depositions/{st['id']}/files"): print(" ", f["filename"], f["filesize"], f["checksum"])
elif cmd == "publish":
    assert "--yes-publish" in sys.argv, "publish needs --yes-publish (irreversible)"
    st = json.load(open(ST)); d = call("POST", f"{API}/deposit/depositions/{st['id']}/actions/publish")
    print("PUBLISHED", d["doi"], d["links"]["html"])
