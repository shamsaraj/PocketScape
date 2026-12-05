"""Headless-Chrome UI test with RCSB/UniProt answered from local fixtures.
usage: python3 tests/ui_test.py FIXTURE_DIR OUT_DIR   (app served at http://localhost:8765)"""
import json, gzip, sys, os, re
from playwright.sync_api import sync_playwright

FIX, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
ents = json.load(open(f"{FIX}/entities.json")); structs = json.load(open(f"{FIX}/structures.json"))
uni = open(f"{FIX}/uniprot_P00519.json").read()

def entry(pid):
    s = structs.get(pid, {}); m = (s.get("experimental_methods") or [""])[0]
    return {"rcsb_id": pid, "struct": {"title": s.get("title")}, "exptl": [{"method": m}],
            "rcsb_entry_info": {"resolution_combined": [s["resolution_angstrom"]] if s.get("resolution_angstrom") else None,
                                "experimental_method": "X-ray" if "X-RAY" in m else "NMR" if "NMR" in m else "EM" if "ELECTRON" in m else "Other",
                                "deposited_atom_count": None},
            "rcsb_accession_info": {"initial_release_date": s.get("initial_release_date")},
            "polymer_entities": [{"rcsb_polymer_entity": {"pdbx_description": r.get("description")},
                "rcsb_polymer_entity_container_identifiers": {"entity_id": r["entity_id"], "asym_ids": r["asym_ids"], "auth_asym_ids": r["auth_asym_ids"], "uniprot_ids": r.get("uniprot_ids") or []},
                "rcsb_polymer_entity_align": [{"reference_database_name": "UniProt", "reference_database_accession": u["accession"],
                    "aligned_regions": u["regions"]} for u in (r.get("uniprot_aligned_regions") or [])]} for r in ents[pid]["records"]],
            "nonpolymer_entities": [{"nonpolymer_comp": {"chem_comp": {"id": "STI", "name": "IMATINIB"}}}] if pid in ("2HYY", "3PYY") else []}

def route(r):
    url = r.request.url
    if "rest.uniprot.org" in url:
        return r.fulfill(status=200, content_type="application/json", body=uni if "/search" not in url else json.dumps({"results": [json.loads(uni)]}))
    if "search.rcsb.org" in url:
        return r.fulfill(status=200, content_type="application/json", body=json.dumps({"result_set": [{"identifier": k} for k in ents]}))
    if "data.rcsb.org/graphql" in url:
        body = json.loads(r.request.post_data)
        if "chem_comp(" in body["query"]:
            smi = {"STI": "Cc1ccc(cc1Nc2nccc(n2)c3cccnc3)NC(=O)c4ccc(cc4)CN5CCN(CC5)C"}
            ids = re.findall(r'(c\d+): chem_comp\(comp_id:"(\w+)"\)', body["query"])
            data = {a: {"chem_comp": {"id": c, "name": "IMATINIB" if c == "STI" else c, "formula": "C29 H31 N7 O" if c == "STI" else ""}, "rcsb_chem_comp_descriptor": {"SMILES_stereo": smi.get(c, ""), "SMILES": smi.get(c, "")}} for a, c in ids}
            return r.fulfill(status=200, content_type="application/json", body=json.dumps({"data": data}))
        ids = body["variables"]["ids"]
        return r.fulfill(status=200, content_type="application/json", body=json.dumps({"data": {"entries": [entry(i) for i in ids if i in ents]}}))
    m = re.search(r"files\.rcsb\.org/download/(\w{4})\.cif\.gz", url)
    if m:
        return r.fulfill(status=200, content_type="application/gzip", body=gzip.compress(open(f"{FIX}/rcsb_pdb/{m.group(1)}.cif", "rb").read()))
    return r.abort()

with sync_playwright() as p:
    b = p.chromium.launch(executable_path="/usr/bin/google-chrome", args=["--use-gl=swiftshader", "--enable-webgl", "--ignore-gpu-blocklist"])
    pg = b.new_page(viewport={"width": 1500, "height": 900}, accept_downloads=True)
    errs = []
    pg.on("console", lambda m: errs.append(m.text) if m.type in ("error",) else None)
    pg.on("pageerror", lambda e: errs.append("PAGEERROR " + str(e)))
    pg.context.route(re.compile(r"^https://"), route)
    pg.goto("http://localhost:8765/"); pg.wait_for_timeout(800); pg.screenshot(path=f"{OUT}/0_welcome.png")
    pg.goto("http://localhost:8765/?q=P00519")
    pg.wait_for_selector("#loadBtn", timeout=20000)
    print("dataset:", pg.inner_text("#dsBody").replace("\n", " | ")[:300])
    pg.screenshot(path=f"{OUT}/1_dataset.png")
    pg.click("#loadBtn")
    pg.wait_for_selector("#objects .obj", timeout=60000)
    pg.wait_for_timeout(1500)
    print("load:", pg.inner_text("#loadInfo"), "|", pg.inner_text("#regionInfo"))
    print("clusters:", pg.inner_text("#clInfo"), "| legend:", pg.inner_text("#legend").replace("\n", " "))
    pg.screenshot(path=f"{OUT}/2_global.png")
    # threshold
    pg.eval_on_selector("#thr", "e => { e.value = 1.0; e.dispatchEvent(new Event('input')); }")
    pg.wait_for_timeout(500); print("cut 1.0:", pg.inner_text("#clInfo"))
    # pocket by typed ligand code
    pg.fill("#psel", "STI"); pg.press("#psel", "Enter")
    pg.wait_for_selector("[data-act=global]", timeout=30000)
    pg.wait_for_timeout(1500)
    print("pocket:", pg.inner_text("#modebar").replace("\n", " ")[:260])
    print("pocket clusters:", pg.inner_text("#clInfo"))
    heads = pg.eval_on_selector_all(".cl-head", "els => els.map(e => e.innerText.replace(/\\n/g,' '))")
    print("groups:", heads)
    pg.screenshot(path=f"{OUT}/3_pocket.png")
    # show all in pocket view
    pg.click("#showAll"); pg.wait_for_timeout(2500); pg.screenshot(path=f"{OUT}/4_pocket_all.png")
    # residue selection
    pg.fill("#psel", "T315"); pg.press("#psel", "Enter"); pg.wait_for_timeout(2500)
    print("residue pocket:", pg.inner_text("#modebar").split("\n")[1][:160])
    with pg.expect_download() as d: pg.click("#exPml")
    pml = open(d.value.path()).read(); print("pml lines:", len(pml.splitlines())); open(f"{OUT}/export.py", "w").write(pml)
    with pg.expect_download() as d: pg.click("#exCsv")
    print("csv head:", open(d.value.path()).read().splitlines()[:3])
    # --- pocket editing via chips and sequence, labels, per-residue chart
    pg.fill("#psel", "STI"); pg.press("#psel", "Enter"); pg.wait_for_timeout(2500)
    chips = pg.eval_on_selector_all("#chipRow .chip", "els => els.map(e => e.textContent)")
    print("chips:", len(chips), chips[:6])
    pg.click("#chipRow .chip >> nth=0"); pg.click("#chipRow .chip >> nth=1")
    print("pending button:", pg.inner_text("[data-act=apply]"))
    pg.click("[data-toggle=seq]"); pg.wait_for_selector("#seqLine .r", timeout=10000)
    pg.click("#seqLine .r[data-u='253']") if pg.query_selector("#seqLine .r[data-u='253']:not(.in)") else None
    pg.click("#seqLine .r[data-u='244']")
    print("pending after sequence:", pg.inner_text("[data-act=apply]"))
    pg.click("[data-act=apply]"); pg.wait_for_timeout(3000)
    print("edited:", pg.inner_text("#modebar").split("\n")[1][:120])
    pg.click("[data-click=label]"); pg.click("#chipRow .chip[data-u='315']"); pg.click("#chipRow .chip[data-u='381']")
    print("label mode:", pg.eval_on_selector("#optLab", "e => e.value"), "labelled chips:", pg.eval_on_selector_all("#chipRow .chip.lab", "els => els.map(e => e.textContent)"))
    pg.check("#optLabAll"); pg.wait_for_timeout(2500)
    pg.screenshot(path=f"{OUT}/6_edit_labels.png")
    pg.uncheck("#optLabAll"); pg.wait_for_timeout(1500)
    pg.screenshot(path=f"{OUT}/7_chart.png")
    # --- display options, one-entry style, 2D ligand
    pg.check("#opt2d"); pg.wait_for_timeout(2500)
    print("2D:", pg.inner_text("#lig2dInfo")[:90], "| options:", pg.eval_on_selector_all("#lig2dSel option", "els => els.map(e => e.textContent)")[:4], "| svg children:", pg.eval_on_selector("#lig2dSvg", "e => e.childElementCount"))
    pg.select_option("#repRes", "ballstick"); pg.wait_for_timeout(800)
    pg.click("#objects .obj:not(.dim) .sw >> nth=0"); pg.wait_for_selector("#objPop:not(.hidden)")
    pg.eval_on_selector("#popColor", "e => { e.value = '#ff00aa'; e.dispatchEvent(new Event('input', {bubbles: true})); }")
    pg.select_option("#popRes", "lines"); pg.select_option("#popLig", "spheres"); pg.wait_for_timeout(800)
    pg.eval_on_selector("#popLigColor", "e => { e.value = '#00cc44'; e.dispatchEvent(new Event('input', {bubbles: true})); }"); pg.wait_for_timeout(600)
    print("swatch:", pg.eval_on_selector("#objects .obj:not(.dim) .sw.custom", "e => e.style.background")[:90])
    print("entry styled:", pg.eval_on_selector_all("#objects .k.styled", "els => els.map(e => e.textContent)"), "custom colour:", pg.eval_on_selector_all("#objects .sw.custom", "els => els.length"))
    pg.click("#popClose"); pg.wait_for_timeout(500)
    # chart: sweep the pointer over the dots; the tooltip must name structures and stay inside the window
    box = pg.eval_on_selector("#resbars", "e => { const r = e.getBoundingClientRect(); return [r.left, r.top, r.width, r.height]; }")
    found = None
    for col in range(32):
        x = box[0] + 34 + (col + 0.5) * ((box[2] - 40) / 32)
        if x > box[0] + box[2] - 4: break
        for y in range(int(box[1] + 8), int(box[1] + box[3] - 34), 3):
            pg.mouse.move(x, y)
            t = pg.inner_text("#tip") if pg.is_visible("#tip") else ""
            if t.find("cluster") >= 0 and t.find("Å") >= 0 and "point at" not in t:
                found = (t.replace("\n", " | ")[:160], pg.eval_on_selector("#tip", "e => [e.getBoundingClientRect().right, window.innerWidth]")); break
        if found: break
    print("dot tooltip:", found)
    if found: pg.screenshot(path=f"{OUT}/10_dot_tip.png")
    pg.screenshot(path=f"{OUT}/9_display_2d.png")
    pg.click("[data-act=global]"); pg.wait_for_timeout(800); print("back:", pg.inner_text("#clTitle"))
    pg.select_option("#repProt", "lines"); pg.wait_for_timeout(1200)
    pg.screenshot(path=f"{OUT}/8_global_seq.png")
    pg.select_option("#optBg", "#000000"); pg.wait_for_timeout(600); pg.screenshot(path=f"{OUT}/5_black.png")
    pg.reload(); pg.wait_for_timeout(800); print("bg after reload:", pg.eval_on_selector("#optBg", "e => e.value"))
    print("console errors:", errs[:10])
    b.close()
