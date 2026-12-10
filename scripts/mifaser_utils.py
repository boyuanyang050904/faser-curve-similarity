"""Shared helpers for the mi-faser similarity-curve project.

Pipeline:
  1. filter UniProt entries            -> filter_uniprot()
  2. fetch gene (CDS + UTR) sequences  -> fetch_coded_by(), fetch_gene_region()
  3. simulate reads                    -> simulate_reads()
  4. 6-frame translate reads           -> six_frame_peptides()
  5. MMseqs2 alignment                 -> run_mmseqs()
  6. per-alignment Id / Sim / %pos    -> alignment_stats(), alignment_positives(), label_alignments()
  7. curve fitting (PyTorch soft-F1)   -> fit_curve(), fit_two_stage(), hard_metrics()
  8. threshold-free evaluation         -> ranking_metrics(), evaluate_curves()
Figures are in figures.py.
"""
from __future__ import annotations

import gzip
import json
import re
import subprocess
import time
from pathlib import Path

import numpy as np

# --------------------------------------------------------------------------
# 1. UniProt filtering
# --------------------------------------------------------------------------
EXP_ECO = "ECO:0000269"                       # experimental evidence used in manual assertion
FULL_EC = re.compile(r"^\d+\.\d+\.\d+\.n?\d+$")   # all four digits present
STRICT_EC = re.compile(r"^\d+\.\d+\.\d+\.\d+$")   # ... and not a preliminary 'n' number


def _name_ecs(entry):
    """EC objects attached to protein names (incl. contains/includes sub-names)."""
    out = []

    def add(names):
        if not names:
            return
        for n in names if isinstance(names, list) else [names]:
            out.extend(n.get("ecNumbers", []))

    pd_ = entry.get("proteinDescription", {})
    add(pd_.get("recommendedName"))
    add(pd_.get("alternativeNames"))
    add(pd_.get("submissionNames"))
    for key in ("contains", "includes"):
        for sub in pd_.get(key, []):
            add(sub.get("recommendedName"))
            add(sub.get("alternativeNames"))
    return out


def _catalytic_ecs(entry):
    """EC numbers given in CATALYTIC ACTIVITY comments."""
    return [c["reaction"] for c in entry.get("comments", [])
            if c.get("commentType") == "CATALYTIC ACTIVITY" and "ecNumber" in c.get("reaction", {})]


def _compatible(partial_ec, ec):
    """'3.2.2.-' is compatible with '3.2.2.6' (prefix), '3.1.26.-' is not."""
    digits = [d for d in partial_ec.split(".") if d != "-"]
    return ec.split(".")[: len(digits)] == digits


def embl_protein_ids(entry):
    return [p["value"]
            for x in entry.get("uniProtKBCrossReferences", []) if x["database"] == "EMBL"
            for p in x.get("properties", []) if p["key"] == "ProteinId" and p["value"] != "-"]


def classify_entry(entry):
    """Return (ec, reason). ec is None when the entry is rejected; reason says why."""
    name_ecs = _name_ecs(entry)
    cat = _catalytic_ecs(entry)
    all_vals = [x["value"] for x in name_ecs] + [r["ecNumber"] for r in cat]
    complete = {v for v in all_vals if FULL_EC.match(v)}
    if len(complete) == 0:
        return None, "no complete EC"
    if len(complete) > 1:
        return None, "multiple complete ECs"
    ec = next(iter(complete))
    if not STRICT_EC.match(ec):
        return None, "preliminary EC (n)"
    if not all(_compatible(v, ec) for v in set(all_vals) if not FULL_EC.match(v)):
        return None, "conflicting partial EC"
    evid = [e["evidenceCode"] for x in name_ecs if x["value"] == ec for e in x.get("evidences", [])]
    evid += [e["evidenceCode"] for r in cat if r["ecNumber"] == ec for e in r.get("evidences", [])]
    if EXP_ECO not in evid:
        return None, "EC not experimentally supported"
    if not embl_protein_ids(entry):
        return None, "no EMBL protein id"
    return ec, "kept"


def load_uniprot_json(path):
    with gzip.open(path, "rt") as fh:
        return json.load(fh)["results"]


# --------------------------------------------------------------------------
# FASTA helpers
# --------------------------------------------------------------------------
def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def write_fasta(records, path, width=0):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            if width:
                for i in range(0, len(seq), width):
                    fh.write(seq[i:i + width] + "\n")
            else:
                fh.write(seq + "\n")


# --------------------------------------------------------------------------
# 2. Gene sequences (INSDC: ENA / GenBank / DDBJ share the same records)
# --------------------------------------------------------------------------
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CODED_BY = re.compile(r'/coded_by="([^"]+)"', re.S)


def _get(url, params, retries=4, pause=0.34, timeout=60):
    """GET with retries. Returns text, '' for a definitive 400/404, raises after `retries` failures."""
    import requests
    for i in range(retries):
        try:
            r = requests.post(url, data=params, timeout=timeout)   # POST: no URL-length limit
            if r.status_code == 200:
                time.sleep(pause)       # NCBI: <= 3 requests / second without API key
                return r.text
            if r.status_code in (400, 404):
                time.sleep(pause)
                return ""
        except Exception:
            pass
        time.sleep(2 ** i)
    raise RuntimeError(f"failed: {url} {str(params)[:200]}")


def _parse_coded_by(text):
    out = {}
    for rec in text.split("//\n"):
        m_ver = re.search(r"^VERSION\s+(\S+)", rec, re.M)
        m_cb = CODED_BY.search(rec)
        if m_ver and m_cb:
            out[m_ver.group(1)] = re.sub(r"\s+", "", m_cb.group(1))
    return out


def fetch_coded_by(protein_ids, batch=200, log=print):
    """INSDC protein_id -> coded_by location string (e.g. 'complement(X:1..300)').

    A batch that fails (or is rejected because of one bad id) is split in half and retried,
    so one problematic id cannot lose a whole batch.
    """
    out = {}
    stack = [protein_ids[i:i + batch] for i in range(0, len(protein_ids), batch)][::-1]
    done = 0
    while stack:
        chunk = stack.pop()
        try:
            text = _get(EUTILS, {"db": "protein", "id": ",".join(chunk), "rettype": "gp", "retmode": "text"})
        except RuntimeError:
            text = None
        if (text is None or text == "") and len(chunk) > 1:
            h = len(chunk) // 2
            stack += [chunk[h:], chunk[:h]]
            continue
        out.update(_parse_coded_by(text or ""))
        done += len(chunk)
        log(f"coded_by: {done}/{len(protein_ids)} ids processed, {len(out)} resolved")
    return out


ENA_EMBL = "https://www.ebi.ac.uk/ena/browser/api/embl/"
ENA_CDS = re.compile(r"^FT   CDS\s+(\S+(?:\nFT {19}[^/\s]\S*)*)", re.M)


def _parse_ena_embl(text):
    """ENA EMBL flat-file text (one or more records) -> {protein_id.version: CDS location}."""
    out = {}
    for rec in text.split("\n//"):
        m_id = re.search(r"^ID   (\S+); SV (\d+);", rec, re.M)
        m_cds = ENA_CDS.search(rec)
        if m_id and m_cds:
            out[f"{m_id.group(1)}.{m_id.group(2)}"] = re.sub(r"\s+|FT", "", m_cds.group(1))
    return out


def fetch_coded_by_ena(protein_ids, batch=100, log=print):
    """INSDC protein_id -> CDS location from ENA (comma-separated batch requests).

    A failing batch is split in half and retried, so one bad id cannot lose a whole batch.
    """
    import requests
    if isinstance(protein_ids, str):
        protein_ids = [protein_ids]
    out = {}
    stack = [protein_ids[i:i + batch] for i in range(0, len(protein_ids), batch)][::-1]
    done = 0
    while stack:
        chunk = stack.pop()
        text = None
        for i in range(4):
            try:
                r = requests.get(ENA_EMBL + ",".join(chunk), timeout=120)
                if r.status_code == 200:
                    text = r.text
                    break
                if r.status_code in (400, 404):
                    break
            except Exception:
                pass
            time.sleep(2 ** i)
        if text is None and len(chunk) > 1:
            h = len(chunk) // 2
            stack += [chunk[h:], chunk[:h]]
            continue
        out.update(_parse_ena_embl(text or ""))
        done += len(chunk)
        if done % 1000 < len(chunk) or not stack:
            log(f"ENA coded_by: {done}/{len(protein_ids)} ids processed, {len(out)} resolved")
    return out


SIMPLE_LOC = re.compile(r"^(complement\()?([A-Za-z0-9_.]+):<?(\d+)\.\.>?(\d+)\)?$")


def parse_simple_location(loc):
    """'complement(ACC:10..300)' -> (ACC, 10, 300, strand). None for join()/odd locations."""
    m = SIMPLE_LOC.match(loc)
    if not m:
        return None
    return m.group(2), int(m.group(3)), int(m.group(4)), (-1 if m.group(1) else 1)


def fetch_gene_region(acc, start, end, strand, flank):
    """Fetch [start-flank, end+flank] on the coding strand.

    Returns (seq, cds_start, cds_end) in 0-based half-open coordinates of the returned
    sequence (coding strand, 5'->3'), or None on failure. NCBI clamps the range to the
    record ends, which we detect from the header.
    """
    lo, hi = max(1, start - flank), end + flank
    text = _get(EUTILS, {"db": "nuccore", "id": acc, "seq_start": lo, "seq_stop": hi,
                         "strand": 1 if strand == 1 else 2, "rettype": "fasta", "retmode": "text"})
    if not text.startswith(">") or text.count(">") != 1:
        return None
    header, *lines = text.strip().split("\n")
    seq = "".join(lines).upper()
    # header looks like  >ACC:lo-hi ...  or  >ACC:chi-lo ...
    m = re.match(r">\S+?:c?(\d+)-(\d+)", header)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        got_lo, got_hi = min(a, b), max(a, b)
    else:                          # whole record returned (range covers everything)
        got_lo, got_hi = 1, len(seq)
    if got_hi - got_lo + 1 != len(seq):
        return None
    if strand == 1:
        cs, ce = start - got_lo, end - got_lo + 1
    else:
        cs, ce = got_hi - end, got_hi - start + 1
    return seq, cs, ce


def build_gene_set(meta, proteins, proc_dir, flank=249, max_ids=4, log=print):
    """For every target pick the first EMBL protein_id whose CDS (+flanks) can be fetched and
    translates to the UniProt sequence. Network results are cached (resumable):
      proc_dir/coded_by.tsv      protein_id -> CDS location
      proc_dir/gene_cache.jsonl  protein_id -> fetched region
    Returns (genes DataFrame, status dict accession -> 'ok' | reason).
    """
    import pandas as pd
    proc_dir = Path(proc_dir)
    pids_of = {r.accession: r.embl_protein_ids.split(";")[:max_ids] for r in meta.itertuples()}
    all_pids = sorted({p for ps in pids_of.values() for p in ps})

    # CDS locations: NCBI (batched) first; ids NCBI cannot return are looked up in ENA
    cb_file = proc_dir / "coded_by.tsv"
    coded_by = dict(l.rstrip("\n").split("\t") for l in open(cb_file)) if cb_file.exists() else {}
    todo = [p for p in all_pids if p not in coded_by]
    if todo:
        got = fetch_coded_by(todo, log=log)
        for p in todo:
            coded_by[p] = got.get(p, "NA")
    missing = [p for p in all_pids if coded_by.get(p) == "NA"]
    if missing:
        got = fetch_coded_by_ena(missing, log=log)
        for p in missing:
            coded_by[p] = got.get(p, "NA_ENA")          # NA_ENA: not found in NCBI nor ENA
            log(f"ENA fallback {p}: {coded_by[p]}")
    if todo or missing:
        with open(cb_file, "w") as fh:
            for p in sorted(coded_by):
                fh.write(f"{p}\t{coded_by[p]}\n")

    cache_file = proc_dir / "gene_cache.jsonl"
    cache = {}
    if cache_file.exists():
        for line in open(cache_file):
            d = json.loads(line)
            cache[d["pid"]] = d

    def region(pid):
        if pid not in cache or cache[pid]["loc"] != coded_by.get(pid, "NA"):   # new / updated location
            loc = parse_simple_location(coded_by.get(pid, "NA"))
            d = {"pid": pid, "loc": coded_by.get(pid, "NA"), "seq": None}
            if loc is not None:
                try:
                    res = fetch_gene_region(*loc, flank=flank)
                except RuntimeError:
                    return d                      # transient failure: not cached, retried next run
                if res is not None:
                    d.update(nuc=loc[0], strand=loc[3], seq=res[0], cds_start=res[1], cds_end=res[2])
            cache[pid] = d
            with open(cache_file, "a") as fh:
                fh.write(json.dumps(d) + "\n")
        return cache[pid]

    genes, status = [], {}
    for i, r in enumerate(meta.itertuples()):
        status[r.accession] = "no usable CDS location"
        for pid in pids_of[r.accession]:
            d = region(pid)
            if not d["seq"]:
                continue
            ok, _ = cds_matches_protein(d["seq"][d["cds_start"]:d["cds_end"]], proteins[r.accession])
            if ok:
                genes.append(dict(accession=r.accession, ec=r.ec, protein_id=pid, nuc_acc=d["nuc"],
                                  strand=d["strand"], cds_start=d["cds_start"], cds_end=d["cds_end"],
                                  gene_len=len(d["seq"]), seq=d["seq"]))
                status[r.accession] = "ok"
                break
            status[r.accession] = "translation mismatch"
        if (i + 1) % 250 == 0:
            log(f"genes: {i + 1}/{len(meta)} targets processed, {len(genes)} ok")
    return pd.DataFrame(genes), status


def cds_matches_protein(cds_nt, protein, min_identity=0.95):
    """Translate CDS (bacterial table 11) and compare with the UniProt sequence."""
    from Bio.Seq import Seq
    nt = cds_nt[: len(cds_nt) // 3 * 3]
    aa = str(Seq(nt).translate(table=11)).rstrip("*")
    if len(aa) != len(protein):
        return False, aa
    same = sum(x == y for x, y in zip(aa[1:], protein[1:]))  # first residue: alt. start codons
    return same / max(1, len(protein) - 1) >= min_identity, aa


# --------------------------------------------------------------------------
# 3. + 4. Reads and peptides
# --------------------------------------------------------------------------
_RC = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def revcomp(s):
    return s.translate(_RC)[::-1]


def simulate_reads(gene_seq, cds_start, cds_end, n_reads, rng, min_len=50, max_len=250):
    """Random reads of length U[min_len,max_len] overlapping the CDS by >=1 nt.

    Each read is taken from the forward or reverse strand with probability 1/2.
    Returns list of (start, length, strand, read_seq).
    """
    G = len(gene_seq)
    reads = []
    for _ in range(n_reads):
        L = int(rng.integers(min_len, max_len + 1))
        L = min(L, G)
        lo = max(0, cds_start - L + 1)        # last nt of read at cds_start
        hi = min(G - L, cds_end - 1)          # first nt of read at cds_end-1
        s = int(rng.integers(lo, hi + 1))
        r = gene_seq[s:s + L]
        strand = 1 if rng.random() < 0.5 else -1
        if strand == -1:
            r = revcomp(r)
        reads.append((s, L, strand, r))
    return reads


def six_frame_peptides(read, min_len=11, table=11):
    """6-frame translation, split at stop codons, keep peptides >= min_len aa."""
    from Bio.Seq import Seq
    out = []
    for strand, s in ((1, read), (-1, revcomp(read))):
        for f in range(3):
            sub = s[f:]
            sub = sub[: len(sub) // 3 * 3]
            if len(sub) < 3 * min_len:
                continue
            prot = str(Seq(sub).translate(table=table))
            for i, pep in enumerate(prot.split("*")):
                if len(pep) >= min_len and "X" not in pep:
                    out.append((strand * (f + 1), i, pep))
    return out


# --------------------------------------------------------------------------
# 5. MMseqs2
# --------------------------------------------------------------------------
MMSEQS_FIELDS = ["query", "target", "qstart", "qend", "tstart", "tend", "alnlen",
                 "mismatch", "gapopen", "pident", "evalue", "bits", "qaln", "taln"]


def run_mmseqs(query_fa, target_fa, out_tsv, tmp_dir, sensitivity=7.5, evalue=1e-3,
               max_seqs=10000, threads=8, extra=()):
    cmd = ["mmseqs", "easy-search", str(query_fa), str(target_fa), str(out_tsv), str(tmp_dir),
           "-s", str(sensitivity), "-e", str(evalue), "--max-seqs", str(max_seqs),
           "--threads", str(threads), "--format-output", ",".join(MMSEQS_FIELDS), *map(str, extra)]
    print(" ".join(cmd))
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    return out_tsv


# --------------------------------------------------------------------------
# 6. Identity / similarity from aligned strings
# --------------------------------------------------------------------------
def _blosum_table():
    """BLOSUM62 as a 128 x 128 lookup table indexed by ASCII codes."""
    from Bio.Align import substitution_matrices
    B = substitution_matrices.load("BLOSUM62")
    T = np.zeros((128, 128), dtype=float)
    for a in B.alphabet:
        for b in B.alphabet:
            T[ord(a), ord(b)] = B[a][b]
    return T


_B = None

# mean BLOSUM62 diagonal over the 20 standard amino acids (= 116 / 20); used only to put
# Sim on a percent-like scale comparable to Id (a constant factor does not change rankings)
BLOSUM62_MEAN_DIAG = 5.8


def alignment_stats(qaln, taln):
    """Return (matches, mismatches, gaps, blosum_sum) ignoring gapped columns.

    L = matches + mismatches; Id = 100 * matches / L;
    Sim = 100 * blosum_sum / (BLOSUM62_MEAN_DIAG * L), where blosum_sum = sum of B(q,t) over the
    match + mismatch positions, i.e. Sim is the mean BLOSUM62 (log-odds) score per aligned position
    relative to the average score of a match.
    """
    global _B
    if _B is None:
        _B = _blosum_table()
    q = np.frombuffer(qaln.encode(), dtype=np.uint8)
    t = np.frombuffer(taln.encode(), dtype=np.uint8)
    gap = (q == 45) | (t == 45)            # '-'
    qa, ta = q[~gap], t[~gap]
    matches = int((qa == ta).sum())
    mism = int(len(qa) - matches)
    blosum_sum = float(_B[qa, ta].sum())
    return matches, mism, int(gap.sum()), blosum_sum


def alignment_positives(qaln, taln):
    """Number of aligned (non-gap) pairs with a positive BLOSUM62 score (identities included).

    PosPct = 100 * positives / L is the '% positives' of BLAST, used here only as a comparison
    measure for the main similarity score Sim.
    """
    global _B
    if _B is None:
        _B = _blosum_table()
    q = np.frombuffer(qaln.encode(), dtype=np.uint8)
    t = np.frombuffer(taln.encode(), dtype=np.uint8)
    gap = (q == 45) | (t == 45)
    return int((_B[q[~gap], t[~gap]] > 0).sum())


LABELED_COLUMNS = ["query", "parent", "parent_ec", "target_acc", "target_ec", "label", "evalue", "bits",
                   "alnlen", "matches", "mismatches", "gaps", "blosum_sum", "positives", "L", "Id", "Sim", "PosPct"]


def label_alignments(aln, ec_of, keep_self_hits=False, extra_cols=()):
    """Add parent/target/EC columns, the label and L, Id, Sim, PosPct to an MMseqs2 result table.

    aln: DataFrame with MMSEQS_FIELDS; ec_of: Series accession -> 4-digit EC of the targets.
    Self-hits (query peptide aligned to its own parent protein) are removed unless keep_self_hits
    (then a boolean column 'self_hit' is added). Alignments with L = 0 (only gapped columns) are dropped.
    extra_cols: further MMseqs2 columns to keep (e.g. qaln, taln).
    """
    import pandas as pd
    aln = aln.copy()
    aln["parent"] = aln["query"].str.split("_").str[0]
    aln["target_acc"] = aln["target"].str.split("|").str[0]
    aln["target_ec"] = aln["target"].str.split("|").str[1]
    aln["parent_ec"] = aln.parent.map(ec_of)
    aln["self_hit"] = aln.parent == aln.target_acc
    if not keep_self_hits:
        aln = aln[~aln.self_hit]
    aln = aln.reset_index(drop=True)
    aln["label"] = aln.parent_ec == aln.target_ec
    st = np.array([alignment_stats(q, t) for q, t in zip(aln.qaln, aln.taln)]).reshape(-1, 4)
    aln["matches"], aln["mismatches"], aln["gaps"], aln["blosum_sum"] = st.T
    aln[["matches", "mismatches", "gaps"]] = aln[["matches", "mismatches", "gaps"]].astype(int)
    aln["positives"] = [alignment_positives(q, t) for q, t in zip(aln.qaln, aln.taln)]
    aln["L"] = aln.matches + aln.mismatches
    aln = aln[aln.L > 0].reset_index(drop=True)
    aln["Id"] = 100 * aln.matches / aln.L
    aln["Sim"] = 100 * aln.blosum_sum / (BLOSUM62_MEAN_DIAG * aln.L)
    aln["PosPct"] = 100 * aln.positives / aln.L
    cols = LABELED_COLUMNS + (["self_hit"] if keep_self_hits else []) + list(extra_cols)
    return aln[cols]


# --------------------------------------------------------------------------
# 7. Curve f(L) = b * L^(-a (1 + exp(-L/1000)))   (values in percent)
# --------------------------------------------------------------------------
MIN_L = 11


def curve_np(L, a, b):
    L = np.asarray(L, dtype=float)
    return b * L ** (-a * (1.0 + np.exp(-L / 1000.0)))


def hard_metrics(X, L, y, a, b, offset=0.0, weights=None):
    """Precision/recall/F1 for 'X - f(L) > offset' (L < 11 always negative)."""
    pred = (X - curve_np(L, a, b) > offset) & (L >= MIN_L)
    w = np.ones_like(X, dtype=float) if weights is None else weights
    tp = float((w * (pred & y)).sum())
    fp = float((w * (pred & ~y)).sum())
    fn = float((w * (~pred & y)).sum())
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * p * r / (p + r) if p + r else 0.0
    return dict(precision=p, recall=r, f1=f, tp=tp, fp=fp, fn=fn)


def fit_curve(X, L, y, inits=((0.32, 480.0),), epochs=600, lr=0.05,
              taus=(8.0, 4.0, 2.0, 1.0, 0.5), seed=0, device="cpu"):
    """Maximise a differentiable soft-F1 with Adam; return best (a, b) by *hard* F1.

    score = X - f(L); P(pos) = sigmoid(score / tau); soft TP/FP/FN are sums of
    probabilities. tau is annealed so the surrogate converges to the step function.
    Parameters: a (free), log b (keeps b > 0).
    """
    import torch
    torch.manual_seed(seed)
    Xt = torch.tensor(X, dtype=torch.float64, device=device)
    Lt = torch.tensor(L, dtype=torch.float64, device=device)
    yt = torch.tensor(y, dtype=torch.float64, device=device)
    valid = (Lt >= MIN_L).double()
    history, best = [], None
    for a0, b0 in inits:
        a = torch.tensor(float(a0), dtype=torch.float64, requires_grad=True, device=device)
        logb = torch.tensor(float(np.log(b0)), dtype=torch.float64, requires_grad=True, device=device)
        opt = torch.optim.Adam([a, logb], lr=lr)
        for tau in taus:
            for _ in range(epochs // len(taus)):
                opt.zero_grad()
                f = torch.exp(logb) * Lt ** (-a * (1 + torch.exp(-Lt / 1000)))
                p = torch.sigmoid((Xt - f) / tau) * valid
                tp = (p * yt).sum()
                fp = (p * (1 - yt)).sum()
                fn = ((1 - p) * yt).sum()
                loss = -(2 * tp) / (2 * tp + fp + fn)
                loss.backward()
                opt.step()
        a_f, b_f = a.item(), float(np.exp(logb.item()))
        m = hard_metrics(X, L, y, a_f, b_f)
        history.append(dict(a0=a0, b0=b0, a=a_f, b=b_f, **m))
        if best is None or m["f1"] > best["f1"]:
            best = dict(a=a_f, b=b_f, **m)
    return best, history


# grid used for stage 1 of the fit (notebook 06 and the E-value sweep in notebook 08)
A_GRID = np.linspace(0.0, 1.2, 49)
B_GRID = np.geomspace(20, 5000, 49)
FIT_SETTINGS = dict(epochs=600, lr=0.01, taus=(4.0, 2.0, 1.0, 0.5), seed=0)


def f1_grid(X, L, y, a_vals, b_vals):
    """Hard F1 for every (a, b) on a grid."""
    return np.array([[hard_metrics(X, L, y, a, b)["f1"] for b in b_vals] for a in a_vals])


def fit_two_stage(X, L, y, a_grid=A_GRID, b_grid=B_GRID, fine=True, **fit_kw):
    """Stage 1 coarse grid -> stage 2 PyTorch soft-F1 from the grid optimum (-> optional fine-grid check).

    Returns a dict with a, b, precision, recall, f1, tp, fp, fn, grid_a, grid_b, grid_f1 (and fine_grid_f1).
    """
    kw = dict(FIT_SETTINGS, **fit_kw)
    F = f1_grid(X, L, y, a_grid, b_grid)
    i, j = np.unravel_index(F.argmax(), F.shape)
    best, _ = fit_curve(X, L, y, inits=((a_grid[i], b_grid[j]),), **kw)
    out = dict(best, grid_a=float(a_grid[i]), grid_b=float(b_grid[j]), grid_f1=float(F.max()))
    if fine:
        a0, b0 = best["a"], best["b"]
        Ff = f1_grid(X, L, y, np.linspace(max(0, a0 - 0.05), a0 + 0.05, 41), np.geomspace(b0 / 1.25, b0 * 1.25, 41))
        out["fine_grid_f1"] = float(Ff.max())
    return out


# --------------------------------------------------------------------------
# 8. Threshold-free evaluation of a curve
# --------------------------------------------------------------------------
# reference curves (identity) from the literature
HSSP_CURVE = (0.32, 480.0)          # Sander & Schneider 1991 / Rost 1999 form, as in the project plan
MIFASER_CURVE = (0.302, 352.3)      # mi-faser 2018 (Zhu et al.)
# curves fitted on the earlier baseline search (MMseqs2 -e 1e-3); notebook 08 refits them and checks these values
BASELINE_CURVES = {"Id": (0.11424479187235173, 108.22172310065798),
                   "Sim": (0.17293385381423085, 152.6557527052395)}


def faser_score(X, L, a, b):
    """X - f(L); alignments with L < 11 get -1e9, i.e. are ranked last (always negative).

    (A finite value instead of -inf because scikit-learn's average_precision_score rejects infinite scores.)
    """
    s = np.asarray(X, float) - curve_np(L, a, b)
    s[np.asarray(L) < MIN_L] = -1e9
    return s


def pr_curve(score, y):
    """Precision and recall at every distinct score threshold (alignments ranked by decreasing score).

    Tied scores are accepted or rejected together, so the result does not depend on the row order.
    """
    o = np.argsort(-score, kind="stable")
    ss, ys = np.asarray(score)[o], np.asarray(y, bool)[o]
    tp = np.cumsum(ys)
    last = np.r_[ss[1:] != ss[:-1], True]          # last alignment of each group of tied scores
    tp, n = tp[last], np.arange(1, len(ys) + 1)[last]
    return tp / n, tp / ys.sum()


def ranking_metrics(X, L, y, a, b, min_precision=(0.8, 0.9)):
    """AUPRC (average precision) of the faser score and the highest recall reached at precision >= p."""
    from sklearn.metrics import average_precision_score
    s = faser_score(X, L, a, b)
    prec, rec = pr_curve(s, y)
    out = dict(AUPRC=float(average_precision_score(y, s)))
    for p in min_precision:
        ok = prec >= p
        out[f"recall_at_P{int(round(100 * p))}"] = float(rec[ok].max()) if ok.any() else 0.0
    return out


def evaluate_curves(df, curves):
    """One row per curve: a, b, hard P/R/F1/TP/FP/FN at score > 0, AUPRC, recall at P >= 0.8 / 0.9.

    curves: list of (label, column, a, b), e.g. ("Sim fitted", "Sim", 0.25, 272.5).
    """
    import pandas as pd
    L = df.L.to_numpy(float); y = df.label.to_numpy(bool)
    rows = []
    for lab, col, a, b in curves:
        X = df[col].to_numpy(float)
        rows.append(dict(curve=lab, X=col, a=a, b=b, **hard_metrics(X, L, y, a, b), **ranking_metrics(X, L, y, a, b)))
    t = pd.DataFrame(rows).set_index("curve")
    t[["tp", "fp", "fn"]] = t[["tp", "fp", "fn"]].astype(int)
    return t


def length_bins(df, queries_len, raw_hit_queries, bins=(0, 11, 20, 30, 50, 84),
                labels=("<11", "11-19", "20-29", "30-49", "50-83")):
    """Alignments, positives and positive rate per L bin + share of query peptides with a hit per length bin.

    queries_len: Series query id -> peptide length; raw_hit_queries: set of queries with >= 1 MMseqs2 hit
    (self-hits included).
    """
    import pandas as pd
    b = pd.cut(df.L, list(bins), right=False, labels=list(labels))
    t = df.groupby(b, observed=False).agg(n=("label", "size"), positives=("label", "sum"))
    t["share_of_alignments"] = t.n / t.n.sum()
    t["positive_rate"] = t.positives / t.n
    q = queries_len.to_frame("len")
    q["raw_hit"] = q.index.isin(raw_hit_queries)
    q["labeled_hit"] = q.index.isin(set(df["query"]))
    qb = pd.cut(q.len, list(bins), right=False, labels=list(labels))
    qt = q.groupby(qb, observed=False).agg(n_queries=("len", "size"), queries_with_hit=("raw_hit", "mean"),
                                            queries_with_labeled_hit=("labeled_hit", "mean"))
    t = t.join(qt)
    t.index.name = "L_bin"
    return t


def sequence_lengths(fasta):
    """Series id -> sequence length."""
    import pandas as pd
    return pd.Series({k: len(v) for k, v in read_fasta(fasta).items()}, name="len")
