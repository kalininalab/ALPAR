"""
Interactive protein annotation report.

Takes a feature importance analysis (FIA) file of the ML step and the mutation annotation
file (mutations_annotations.tsv, written from the snippy outputs) and creates a single,
self-contained HTML file (no internet connection needed) that shows the important
mutations on the proteins they fall in:

  * one card per protein with a lollipop track: mutation position on the protein,
    stick height = importance, colour = effect class
  * the protein sequence with mutated residues highlighted, when a reference GenBank
    file is given
  * a searchable, sortable table of all important features, including features that
    are not in a protein (gene presence/absence clusters, intergenic mutations)
"""

import html
import json
import math
import os
import re

_THREE_TO_ONE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
                 "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
                 "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Sec": "U", "Pyl": "O", "Ter": "*", "Xaa": "X"}

_PROTEIN_CHANGE = re.compile(r"p\.\(?((?:[A-Z][a-z]{2})+|\*)(\d+)")
_EMPTY = {"", "none", "nan", "na", "."}
_UNNAMED_PROTEIN_WINDOW = 5000  # bp, mutations of unnamed proteins with the same product closer than this are grouped


def _clean(value):
    value = (value or "").strip()
    return "" if value.lower() in _EMPTY else value


def read_fia_file(fia_file):
    """
    Reads both FIA formats written by the ML step:
      gini / weights:          feature<TAB>importance
      permutation importance:  feature;mean;+/-std
    Annotated FIA files (Annotated_*, ';' separated with a header line) are read too.
    Returns a list of dicts with keys feature, importance, std.
    """
    features = []
    with open(fia_file, "r") as infile:
        for line in infile:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("Mutation;ImportanceValue"):
                continue
            if "\t" in line:
                parts = line.split("\t")
            else:
                parts = line.split(";")
            if len(parts) < 2:
                continue
            try:
                importance = float(parts[1].strip())
            except ValueError:
                continue
            std = None
            if len(parts) > 2 and parts[2].strip().startswith("+/-"):
                try:
                    std = float(parts[2].strip()[3:])
                except ValueError:
                    std = None
            features.append({"feature": parts[0].strip(), "importance": importance, "std": std})
    return features


def read_mutation_annotations(annotation_file):
    """
    Reads mutations_annotations.tsv: Mutation, EFFECT, GENE, PRODUCT and, for files written
    by newer versions, FTYPE, STRAND, NT_POS, AA_POS, LOCUS_TAG.
    """
    annotations = {}
    if annotation_file is None or not os.path.exists(annotation_file):
        return annotations
    keys = ["effect", "gene", "product", "ftype", "strand", "nt_pos", "aa_pos", "locus_tag"]
    with open(annotation_file, "r") as infile:
        for line in infile:
            parts = line.rstrip("\n").split("\t")
            if not parts[0].strip() or parts[0].strip() == "Mutation":
                continue
            record = {key: _clean(parts[i + 1]) if len(parts) > i + 1 else "" for i, key in enumerate(keys)}
            annotations[parts[0].strip()] = record
    return annotations


def read_genbank(genbank_file):
    """
    Minimal GenBank reader (no Biopython needed). For every CDS with a /translation returns an entry
    {"sequence", "gene", "locus_tag", "product", "record", "start", "end"} (1-based, inclusive coordinates).
    Returns (proteins, cds_list): proteins is indexed by locus tag and gene name, cds_list has all entries.
    """
    proteins, cds_list = {}, []
    if genbank_file is None or not os.path.exists(genbank_file):
        return proteins, cds_list

    def _store(record, location, qualifiers):
        sequence = qualifiers.get("translation", "").replace(" ", "")
        if not sequence:
            return
        coordinates = [int(c) for c in re.findall(r"\d+", location)]
        entry = {"sequence": sequence, "gene": qualifiers.get("gene", ""), "locus_tag": qualifiers.get("locus_tag", ""),
                 "product": qualifiers.get("product", ""), "record": record,
                 "start": min(coordinates) if coordinates else None, "end": max(coordinates) if coordinates else None}
        cds_list.append(entry)
        for key in (entry["locus_tag"], entry["gene"]):
            if key and key not in proteins:
                proteins[key] = entry

    record = ""
    in_features = in_cds = in_location = False
    qualifiers, location, current_key = {}, "", None
    with open(genbank_file, "r") as infile:
        for raw in infile:
            line = raw.rstrip("\n")
            if line.startswith("LOCUS"):
                record = line.split()[1] if len(line.split()) > 1 else ""
                continue
            if line.startswith("FEATURES"):
                in_features = True
                continue
            if line.startswith("ORIGIN") or line.startswith("//"):
                if in_cds:
                    _store(record, location, qualifiers)
                in_features = in_cds = in_location = False
                qualifiers, location, current_key = {}, "", None
                continue
            if not in_features:
                continue
            if len(line) > 5 and line[5] != " ":
                # new feature
                if in_cds:
                    _store(record, location, qualifiers)
                in_cds = line[5:21].strip() == "CDS"
                in_location = in_cds
                qualifiers, location, current_key = {}, line[21:].strip(), None
                continue
            if not in_cds:
                continue
            stripped = line.strip()
            if stripped.startswith("/"):
                in_location = False
                key, _, value = stripped[1:].partition("=")
                current_key = key
                qualifiers[key] = value.strip('"')
            elif in_location:
                location += stripped
            elif current_key is not None:
                joiner = "" if current_key == "translation" else " "
                qualifiers[current_key] = (qualifiers[current_key] + joiner + stripped.strip('"')).strip()
    return proteins, cds_list


def read_genbank_proteins(genbank_file):
    """{locus tag or gene name: protein entry} for every CDS with a translation, see read_genbank."""
    return read_genbank(genbank_file)[0]


def _cds_at(cds_list, genome_position, product=""):
    """The CDS containing a genome position. Mutation names carry no contig, so when several records have a CDS
    at that position, the one with the same product is used; if that is still ambiguous, None is returned."""
    hits = [c for c in cds_list if c["start"] is not None and c["start"] <= genome_position <= c["end"]]
    if len(hits) > 1 and product:
        hits = [c for c in hits if c["product"] == product] or hits
    return hits[0] if len(hits) == 1 else None


def effect_class(effect):
    effect = (effect or "").lower()
    if "frameshift" in effect:
        return "frameshift"
    if "stop_gained" in effect or "stop_lost" in effect or "start_lost" in effect:
        return "stop/start"
    if "inframe" in effect or "disruptive" in effect:
        return "inframe indel"
    if "missense" in effect:
        return "missense"
    if "synonymous" in effect or "stop_retained" in effect:
        return "synonymous"
    if "upstream" in effect or "downstream" in effect or "intergenic" in effect:
        return "non-coding"
    if effect:
        return "other"
    return "unannotated"


def parse_protein_change(effect, aa_pos):
    """Returns (position, protein_length, short_change, reference_residue) from snpEff annotation fields, values may be None."""
    position, length, short, ref_residue = None, None, "", None
    match = _PROTEIN_CHANGE.search(effect or "")
    if match:
        position = int(match.group(2))
        # multi residue changes (p.IleAla188ThrThr) start at the first residue
        ref_residue = _THREE_TO_ONE.get(match.group(1)[:3], match.group(1)[:3])
        hgvs = effect[match.start():].split()[0]
        short = hgvs[2:]
        for three, one in _THREE_TO_ONE.items():
            short = short.replace(three, one)
    if aa_pos:
        pieces = aa_pos.split("/")
        try:
            if position is None and pieces[0].strip():
                position = int(pieces[0])
            if len(pieces) > 1 and pieces[1].strip():
                length = int(pieces[1])
        except ValueError:
            pass
    return position, length, short, ref_residue


def _parse_mutation_name(feature):
    """Mutation names look like '1234','C:T','snp'. Returns (genome_position, change, type) or None."""
    parts = [p.strip().strip("'") for p in feature.split(",")]
    if len(parts) == 3 and parts[0].isdigit():
        return int(parts[0]), parts[1], parts[2]
    return None


def build_report_data(fia_file, annotation_file=None, genbank_file=None, title=None, task=None, antibiotic=None, model=None):
    features = read_fia_file(fia_file)
    annotations = read_mutation_annotations(annotation_file)
    proteins_ref, cds_list = read_genbank(genbank_file)

    rows = []
    proteins = {}
    unnamed_groups = {}
    for rank, item in enumerate(sorted(features, key=lambda x: x["importance"], reverse=True), 1):
        feature = item["feature"]
        ann = annotations.get(feature, {})
        parsed = _parse_mutation_name(feature)
        effect = ann.get("effect", "")
        position, length, short, ref_residue = parse_protein_change(effect, ann.get("aa_pos", ""))
        gene = ann.get("gene", "")
        locus_tag = ann.get("locus_tag", "")
        if not locus_tag and position and parsed and cds_list:
            # Older annotation files have no locus tag: take it from the reference CDS at the mutation position
            # (the reference residue check below drops the reference if it does not fit)
            cds = _cds_at(cds_list, parsed[0], ann.get("product", ""))
            if cds is not None and (not gene or not cds["gene"] or cds["gene"] == gene):
                locus_tag = cds["locus_tag"]
                gene = gene or cds["gene"]
        protein_key = gene or locus_tag
        if not protein_key and position and parsed and ann.get("product", ""):
            # No gene name or locus tag (older annotation files): proteins are told apart by product and genomic
            # location, otherwise e.g. all "hypothetical protein" mutations would end up in one protein
            product = ann.get("product", "")
            protein_key = next((key for key, p in unnamed_groups.items() if p["product"] == product
                                and any(abs(parsed[0] - g) <= _UNNAMED_PROTEIN_WINDOW for g in p["genome_positions"])), None)
            if protein_key is None:
                protein_key = f"unnamed protein (~{parsed[0]:,} bp)"
                unnamed_groups[protein_key] = {"product": product, "genome_positions": []}
            unnamed_groups[protein_key]["genome_positions"].append(parsed[0])

        if parsed is None:
            kind = "gene presence/absence"
        elif position is not None and protein_key:
            kind = "protein"
        else:
            kind = "nucleotide"

        row = {
            "rank": rank,
            "feature": feature,
            "importance": item["importance"],
            "std": item["std"],
            "kind": kind,
            "genome_pos": parsed[0] if parsed else None,
            "change": parsed[1] if parsed else "",
            "mut_type": parsed[2] if parsed else "",
            "effect": effect,
            "effect_class": effect_class(effect) if parsed else "gene presence/absence",
            "gene": gene,
            "locus_tag": locus_tag,
            "product": ann.get("product", ""),
            "aa_pos": position,
            "aa_change": short,
            "ref_residue": ref_residue,
            "protein": protein_key if kind == "protein" else "",
        }
        rows.append(row)

        if kind == "protein":
            protein = proteins.setdefault(protein_key, {"name": protein_key, "gene": gene, "locus_tag": locus_tag,
                                                        "product": ann.get("product", ""), "length": None,
                                                        "sequence": "", "mutations": []})
            if length:
                protein["length"] = max(protein["length"] or 0, length)
            protein["mutations"].append(rank)

    for protein in proteins.values():
        ref = proteins_ref.get(protein["locus_tag"]) or proteins_ref.get(protein["gene"])
        if ref:
            sequence = ref["sequence"].rstrip("*")
            # The reference protein is only shown if it agrees with the reference residues of the mutations,
            # a different reference genome (or a different gene with the same name) would be misleading
            checks = [rows[r - 1] for r in protein["mutations"] if rows[r - 1]["ref_residue"] not in (None, "*", "X")]
            agree = sum(1 for row in checks if 0 < row["aa_pos"] <= len(sequence) and sequence[row["aa_pos"] - 1] == row["ref_residue"])
            if checks and agree < len(checks):
                protein["sequence_warning"] = (f"reference sequence ignored: {len(checks) - agree} of {len(checks)} mutated residues "
                                               f"do not match {os.path.basename(genbank_file)}")
                print(f"Warning: {protein['name']}: {protein['sequence_warning']}")
            else:
                protein["sequence"] = sequence
                if not protein["product"]:
                    protein["product"] = ref["product"]
        if protein["length"] is None:
            if protein["sequence"]:
                protein["length"] = len(protein["sequence"])
            else:
                positions = [rows[r - 1]["aa_pos"] for r in protein["mutations"]]
                # Length unknown (older annotation files): leave some room after the last mutation
                protein["length"] = max(10, int(math.ceil(max(positions) * 1.25 / 10.0)) * 10) if positions else 10
                protein["length_estimated"] = True
        importance = [rows[r - 1]["importance"] for r in protein["mutations"]]
        protein["max_importance"] = max(importance)
        protein["sum_importance"] = sum(importance)

    protein_list = sorted(proteins.values(), key=lambda p: p["sum_importance"], reverse=True)

    return {
        "title": title or f"Protein annotation report: {os.path.basename(fia_file)}",
        "source_fia": os.path.basename(fia_file),
        "source_annotation": os.path.basename(annotation_file) if annotation_file else "",
        "source_genbank": os.path.basename(genbank_file) if genbank_file else "",
        "task": task or "",
        "antibiotic": antibiotic or "",
        "model": model or "",
        "features": rows,
        "proteins": protein_list,
    }


def create_protein_annotation_report(fia_file, output_html, annotation_file=None, genbank_file=None, title=None, task=None, antibiotic=None, model=None):
    """Writes the interactive HTML report and returns its path."""
    data = build_report_data(fia_file, annotation_file, genbank_file, title, task, antibiotic, model)
    payload = json.dumps(data, allow_nan=False, default=str).replace("</", "<\\/")
    page = _HTML_TEMPLATE.replace("__TITLE__", html.escape(data["title"])).replace("__DATA__", payload)
    with open(output_html, "w", encoding="utf-8") as ofile:
        ofile.write(page)
    return output_html


_HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
  :root {
    --bg: #f7f7f5; --panel: #ffffff; --text: #1d1d1f; --muted: #6b6b70; --line: #e2e2e0; --accent: #2f5fd0;
    --missense: #2f5fd0; --synonymous: #9a9aa0; --stopstart: #c2362f; --frameshift: #d17a00; --inframe: #7b4bc4;
    --noncoding: #2b8a6e; --other: #555; --gpa: #8a6d3b; --hl: #ffe27a;
  }
  @media (prefers-color-scheme: dark) {
    :root { --bg: #161618; --panel: #1f1f22; --text: #ececef; --muted: #a0a0a8; --line: #333338; --accent: #7a9cff;
            --missense: #7a9cff; --synonymous: #7d7d85; --stopstart: #ff6b61; --frameshift: #ffae42; --inframe: #b58cff;
            --noncoding: #4cc79f; --other: #bbb; --gpa: #d6b26e; --hl: #6b5a12; }
  }
  * { box-sizing: border-box; }
  body { margin: 0; font: 14px/1.45 -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; background: var(--bg); color: var(--text); }
  header { padding: 20px 28px 12px; border-bottom: 1px solid var(--line); background: var(--panel); }
  h1 { font-size: 20px; margin: 0 0 6px; font-weight: 600; }
  .meta { color: var(--muted); font-size: 13px; display: flex; flex-wrap: wrap; gap: 4px 18px; }
  .stats { display: flex; gap: 12px; margin-top: 12px; flex-wrap: wrap; }
  .stat { background: var(--bg); border: 1px solid var(--line); border-radius: 8px; padding: 6px 12px; }
  .stat b { font-size: 18px; display: block; }
  .stat span { color: var(--muted); font-size: 12px; }
  .controls { position: sticky; top: 0; z-index: 5; display: flex; flex-wrap: wrap; gap: 10px 18px; align-items: center; padding: 10px 28px; background: var(--panel); border-bottom: 1px solid var(--line); }
  .controls input[type=search] { padding: 6px 10px; border: 1px solid var(--line); border-radius: 6px; min-width: 260px; background: var(--bg); color: var(--text); }
  .controls label { color: var(--muted); font-size: 13px; display: inline-flex; align-items: center; gap: 6px; }
  .legend { display: flex; gap: 6px; flex-wrap: wrap; }
  .chip { border: 1px solid var(--line); border-radius: 999px; padding: 2px 10px 2px 8px; font-size: 12px; cursor: pointer; user-select: none; display: inline-flex; align-items: center; gap: 6px; background: var(--bg); color: var(--text); }
  .chip.off { opacity: .35; }
  .dot { width: 10px; height: 10px; border-radius: 50%; display: inline-block; }
  main { padding: 18px 28px 40px; display: grid; grid-template-columns: minmax(0, 1fr); gap: 18px; }
  .tablewrap { overflow-x: auto; border-radius: 10px; }
  section > h2 { font-size: 15px; margin: 0 0 10px; font-weight: 600; }
  .cards { display: grid; gap: 12px; }
  .card { background: var(--panel); border: 1px solid var(--line); border-radius: 10px; padding: 12px 16px; }
  .card-head { display: flex; justify-content: space-between; gap: 12px; align-items: baseline; flex-wrap: wrap; }
  .card-head .name { font-weight: 600; font-size: 15px; }
  .card-head .product { color: var(--muted); }
  .card-head .info { color: var(--muted); font-size: 12px; }
  svg.track { width: 100%; height: 120px; display: block; margin-top: 6px; overflow: visible; }
  svg.track .axis { stroke: var(--line); stroke-width: 10; stroke-linecap: round; }
  svg.track text { fill: var(--muted); font-size: 11px; }
  svg.track .stick { stroke-width: 1.5; }
  svg.track .head { cursor: pointer; stroke: var(--panel); stroke-width: 1.5; }
  svg.track .head.sel { stroke: var(--text); stroke-width: 2.5; }
  details { margin-top: 6px; }
  summary { cursor: pointer; color: var(--accent); font-size: 13px; }
  .seq { font: 12px/1.6 ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; word-break: break-all; margin-top: 8px; background: var(--bg); border-radius: 6px; padding: 8px 10px; }
  .seq mark { background: var(--hl); color: inherit; border-radius: 2px; cursor: help; font-weight: 700; }
  .seq .num { color: var(--muted); user-select: none; }
  table { width: 100%; border-collapse: collapse; background: var(--panel); border: 1px solid var(--line); border-radius: 10px; overflow: hidden; }
  th, td { text-align: left; padding: 6px 10px; border-bottom: 1px solid var(--line); vertical-align: top; }
  th { cursor: pointer; user-select: none; font-weight: 600; font-size: 12px; color: var(--muted); background: var(--bg); }
  th.sorted::after { content: " \25BE"; } th.sorted.asc::after { content: " \25B4"; }
  td.num { font-variant-numeric: tabular-nums; text-align: right; white-space: nowrap; }
  tr.sel td { background: var(--hl); }
  tr:hover td { background: color-mix(in srgb, var(--accent) 8%, transparent); }
  td .bar { height: 6px; background: var(--accent); border-radius: 3px; margin-top: 3px; }
  .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 12px; }
  .empty { color: var(--muted); padding: 12px; }
  #tip { position: fixed; pointer-events: none; background: var(--text); color: var(--bg); padding: 6px 9px; border-radius: 6px; font-size: 12px; max-width: 360px; display: none; z-index: 20; }
</style>
</head>
<body>
<header>
  <h1 id="title"></h1>
  <div class="meta" id="meta"></div>
  <div class="stats" id="stats"></div>
</header>
<div class="controls">
  <input type="search" id="q" placeholder="Search gene, product, mutation, effect...">
  <label>Min. importance <input type="range" id="minimp" min="0" max="100" value="0"> <span id="minimpv"></span></label>
  <div class="legend" id="legend"></div>
</div>
<main>
  <section><h2>Proteins with important mutations</h2><div class="cards" id="cards"></div></section>
  <section><h2>All important features</h2><div class="tablewrap"><table id="tbl"><thead></thead><tbody></tbody></table></div></section>
</main>
<div id="tip"></div>
<script id="report-data" type="application/json">__DATA__</script>
<script>
(function () {
  const data = JSON.parse(document.getElementById("report-data").textContent);
  const classes = [
    ["missense", "--missense"], ["synonymous", "--synonymous"], ["stop/start", "--stopstart"], ["frameshift", "--frameshift"],
    ["inframe indel", "--inframe"], ["non-coding", "--noncoding"], ["other", "--other"], ["unannotated", "--other"],
    ["gene presence/absence", "--gpa"]
  ];
  const css = getComputedStyle(document.documentElement);
  const colorOf = c => { const e = classes.find(x => x[0] === c); return css.getPropertyValue(e ? e[1] : "--other").trim(); };
  const present = new Set(data.features.map(f => f.effect_class));
  const enabled = new Set(present);
  const maxImp = Math.max(1e-12, ...data.features.map(f => Math.abs(f.importance)));
  const byRank = new Map(data.features.map(f => [f.rank, f]));
  let selected = null, sortKey = "rank", sortAsc = true;
  const esc = s => String(s == null ? "" : s).replace(/[&<>"']/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c]));
  const fmt = v => v == null ? "" : (Math.abs(v) >= 1e-3 || v === 0 ? (+v).toPrecision(4).replace(/\.?0+$/, "") : (+v).toExponential(2));

  document.getElementById("title").textContent = data.title;
  const meta = [["Antibiotic", data.antibiotic], ["Model", data.model], ["Task", data.task], ["Importance file", data.source_fia],
                ["Annotation", data.source_annotation], ["Reference", data.source_genbank]].filter(m => m[1]);
  document.getElementById("meta").innerHTML = meta.map(m => `<span>${esc(m[0])}: <b>${esc(m[1])}</b></span>`).join("");
  const kinds = k => data.features.filter(f => f.kind === k).length;
  document.getElementById("stats").innerHTML = [
    [data.features.length, "important features"], [data.proteins.length, "proteins"], [kinds("protein"), "protein mutations"],
    [kinds("nucleotide"), "other mutations"], [kinds("gene presence/absence"), "gene presence/absence"]
  ].map(s => `<div class="stat"><b>${s[0]}</b><span>${s[1]}</span></div>`).join("");

  const legend = document.getElementById("legend");
  classes.filter(c => present.has(c[0])).forEach(([name]) => {
    const chip = document.createElement("span");
    chip.className = "chip";
    chip.innerHTML = `<span class="dot" style="background:${colorOf(name)}"></span>${esc(name)}`;
    chip.onclick = () => { enabled.has(name) ? enabled.delete(name) : enabled.add(name); chip.classList.toggle("off"); render(); };
    legend.appendChild(chip);
  });

  const q = document.getElementById("q"), minimp = document.getElementById("minimp"), minimpv = document.getElementById("minimpv");
  q.oninput = render; minimp.oninput = render;
  const threshold = () => maxImp * (+minimp.value) / 100;
  const visible = f => {
    if (!enabled.has(f.effect_class) || Math.abs(f.importance) < threshold()) return false;
    const s = q.value.trim().toLowerCase();
    if (!s) return true;
    return [f.feature, f.gene, f.locus_tag, f.product, f.effect, f.aa_change, f.kind].some(v => String(v || "").toLowerCase().includes(s));
  };

  const tip = document.getElementById("tip");
  const showTip = (ev, html) => { tip.innerHTML = html; tip.style.display = "block"; moveTip(ev); };
  const moveTip = ev => { tip.style.left = Math.min(ev.clientX + 14, innerWidth - tip.offsetWidth - 8) + "px"; tip.style.top = (ev.clientY + 14) + "px"; };
  const hideTip = () => { tip.style.display = "none"; };
  const tipHtml = f => `<b>${esc(f.aa_change || f.feature)}</b> &middot; rank ${f.rank}<br>importance ${fmt(f.importance)}${f.std != null ? " &plusmn; " + fmt(f.std) : ""}<br>${esc(f.effect || f.kind)}${f.genome_pos != null ? "<br>genome position " + f.genome_pos + " (" + esc(f.change) + ")" : ""}`;

  function select(rank, scroll) {
    selected = selected === rank ? null : rank;
    render();
    if (scroll && selected != null) {
      const row = document.querySelector(`tr[data-rank="${selected}"]`);
      if (row) row.scrollIntoView({block: "center", behavior: "smooth"});
    }
  }

  function track(p, muts, W) {
    const H = 120, x0 = 10, x1 = W - 10, base = 92, top = 14;
    const X = pos => x0 + (x1 - x0) * (Math.min(pos, p.length) - 0.5) / Math.max(p.length, 1);
    let s = `<svg class="track" viewBox="0 0 ${W} ${H}">`;
    s += `<line class="axis" x1="${x0}" x2="${x1}" y1="${base + 6}" y2="${base + 6}"/>`;
    const ticks = 5;
    for (let i = 0; i <= ticks; i++) {
      const pos = Math.max(1, Math.round(p.length * i / ticks));
      const label = p.length_estimated && i === ticks ? "?" : pos;
      s += `<text x="${X(pos)}" y="${H - 2}" text-anchor="${i === 0 ? "start" : i === ticks ? "end" : "middle"}">${label}</text>`;
    }
    muts.slice().sort((a, b) => Math.abs(a.importance) - Math.abs(b.importance)).forEach(f => {
      const x = X(f.aa_pos), y = Math.min(base - 10, base - (base - top) * Math.abs(f.importance) / maxImp), c = colorOf(f.effect_class);
      s += `<line class="stick" x1="${x}" x2="${x}" y1="${base}" y2="${y}" stroke="${c}"/>`;
      s += `<circle class="head${selected === f.rank ? " sel" : ""}" data-rank="${f.rank}" cx="${x}" cy="${y}" r="6" fill="${c}"/>`;
    });
    return s + "</svg>";
  }

  function sequence(p, muts) {
    if (!p.sequence) return "";
    const marks = new Map();
    muts.forEach(f => { const l = marks.get(f.aa_pos) || []; l.push(f); marks.set(f.aa_pos, l); });
    let out = "";
    for (let i = 0; i < p.sequence.length; i++) {
      if (i % 60 === 0) out += (i ? "<br>" : "") + `<span class="num">${String(i + 1).padStart(5, " ")} </span>`;
      else if (i % 10 === 0) out += " ";
      const aa = esc(p.sequence[i]), m = marks.get(i + 1);
      out += m ? `<mark data-rank="${m[0].rank}" title="${esc(m.map(f => (f.aa_change || f.feature) + " (" + fmt(f.importance) + ")").join(", "))}">${aa}</mark>` : aa;
    }
    return `<details><summary>Protein sequence (${p.sequence.length} aa)</summary><div class="seq">${out}</div></details>`;
  }

  function renderCards() {
    const cards = document.getElementById("cards");
    const W = Math.max(300, cards.clientWidth - 34);
    const openState = new Map([...cards.querySelectorAll(".card")].map(c => [c.dataset.name, !!(c.querySelector("details") || {}).open]));
    const html = data.proteins.map(p => {
      const muts = p.mutations.map(r => byRank.get(r)).filter(visible);
      if (!muts.length) return "";
      const info = [p.locus_tag && p.locus_tag !== p.name ? "locus " + p.locus_tag : "", (p.length_estimated ? "protein length unknown" : p.length + " aa"),
                    muts.length + " mutation" + (muts.length > 1 ? "s" : ""), p.sequence_warning || ""].filter(Boolean).join(" · ");
      return `<div class="card" data-name="${esc(p.name)}"><div class="card-head"><div><span class="name">${esc(p.name)}</span> <span class="product">${esc(p.product)}</span></div><div class="info">${esc(info)}</div></div>${track(p, muts, W)}${sequence(p, muts)}</div>`;
    }).join("");
    cards.innerHTML = html || `<div class="empty">No protein-level mutations match the current filters.</div>`;
    cards.querySelectorAll(".card").forEach(c => { if (openState.get(c.dataset.name)) { const d = c.querySelector("details"); if (d) d.open = true; } });
    cards.querySelectorAll("[data-rank]").forEach(el => {
      const f = byRank.get(+el.dataset.rank);
      el.addEventListener("mouseenter", ev => showTip(ev, tipHtml(f)));
      el.addEventListener("mousemove", moveTip);
      el.addEventListener("mouseleave", hideTip);
      el.addEventListener("click", () => select(f.rank, true));
    });
  }

  const columns = [
    ["rank", "#", "num"], ["importance", "Importance", "num"], ["feature", "Feature", "mono"], ["kind", "Type", ""],
    ["gene", "Gene", ""], ["aa_change", "Protein change", "mono"], ["effect_class", "Effect class", ""], ["effect", "Effect", "mono"], ["product", "Product", ""]
  ];

  function renderTable() {
    const thead = document.querySelector("#tbl thead"), tbody = document.querySelector("#tbl tbody");
    thead.innerHTML = "<tr>" + columns.map(c => `<th data-key="${c[0]}" class="${sortKey === c[0] ? "sorted" + (sortAsc ? " asc" : "") : ""}">${c[1]}</th>`).join("") + "</tr>";
    thead.querySelectorAll("th").forEach(th => th.onclick = () => {
      const k = th.dataset.key; sortAsc = sortKey === k ? !sortAsc : (k !== "importance"); sortKey = k; renderTable();
    });
    const rows = data.features.filter(visible).sort((a, b) => {
      let x = a[sortKey], y = b[sortKey];
      if (x == null || x === "") return 1; if (y == null || y === "") return -1;
      const r = typeof x === "number" ? x - y : String(x).localeCompare(String(y));
      return sortAsc ? r : -r;
    });
    tbody.innerHTML = rows.map(f => `<tr data-rank="${f.rank}" class="${selected === f.rank ? "sel" : ""}">` + columns.map(([k, , cls]) => {
      if (k === "importance") return `<td class="num">${fmt(f.importance)}${f.std != null ? " &plusmn; " + fmt(f.std) : ""}<div class="bar" style="width:${(100 * Math.abs(f.importance) / maxImp).toFixed(1)}%;background:${colorOf(f.effect_class)}"></div></td>`;
      if (k === "effect_class") return `<td><span class="dot" style="background:${colorOf(f.effect_class)}"></span> ${esc(f.effect_class)}</td>`;
      return `<td class="${cls}">${esc(f[k])}</td>`;
    }).join("") + "</tr>").join("") || `<tr><td colspan="${columns.length}" class="empty">No features match the current filters.</td></tr>`;
    tbody.querySelectorAll("tr[data-rank]").forEach(tr => tr.onclick = () => select(+tr.dataset.rank, false));
  }

  function render() {
    minimpv.textContent = fmt(threshold());
    renderCards();
    renderTable();
  }
  render();
  let resizeTimer = null;
  addEventListener("resize", () => { clearTimeout(resizeTimer); resizeTimer = setTimeout(renderCards, 150); });
})();
</script>
</body>
</html>
"""
