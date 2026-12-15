"""Local web UI for BioKit (standard library only). Run: python ui/server.py

Every result comes from the biotoolkit modules; nothing is recomputed in the browser.
"""

import argparse
import json
import sys
import webbrowser
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

from biotoolkit import cli, lab1_dna, lab2_ops, lab5_motif_score, lab7_rearrangements  # noqa: E402

MAX_BODY = 1_000_000
MAX_SEQ = 20_000
MAX_DISTANCES = 66  # 12 points
MAX_PERM = 60


def _text(handler, **values):
    """Run a CLI command handler, so the UI shows exactly what `toolkit` prints."""
    return handler(argparse.Namespace(**values))


def _limit(condition, message):
    if not condition:
        raise cli.CliError(message)


def api_sequence(d):
    records = lab1_dna.parse_fasta(d["fasta"])
    _limit(records, "no FASTA records found")
    name = d.get("record") or next(iter(records))
    _limit(name in records, f"no record named {name}")
    seq = cli._clean_dna(records[name])
    _limit(len(seq) <= MAX_SEQ, f"sequence is longer than {MAX_SEQ} bases")
    site = cli._clean_dna(d["enzyme"], "enzyme site")
    offset, window = int(d["cutOffset"]), int(d["window"])
    _limit(window >= 1, "window must be at least 1")
    text = _text(cli.cmd_digest, sequence=seq, enzyme=site, cut_offset=offset)
    w = min(window, len(seq))
    start, best, best_gc = lab1_dna.most_gc_rich_window(seq, window)
    protein = lab2_ops.translate(lab2_ops.transcribe(seq))
    return {
        "records": [
            {"name": n, "length": len(s), "gc": lab1_dna.gc_content(s)} for n, s in records.items()
        ],
        "name": name,
        "length": len(seq),
        "gc": lab1_dna.gc_content(seq),
        "hydrogenBonds": lab1_dna.hydrogen_bonds(seq),
        "reverseComplement": lab1_dna.reverse_complement(seq),
        "protein": protein,
        "palindromic": lab1_dna.is_palindromic_site(site),
        "sites": lab1_dna.find_sites(seq, site),
        "fragments": [len(f) for f in lab2_ops.digest(seq, site, offset)],
        "cutOffset": offset,
        "window": w,
        "gcPlot": [lab1_dna.gc_content(seq[i:i + w]) for i in range(len(seq) - w + 1)],
        "richest": {"start": start + 1, "sequence": best, "gc": best_gc},
        "text": text,
    }


def api_mutate(d):
    return {"text": _text(cli.cmd_mutate, original=d["original"], mutated=d["mutated"])}


def api_pdp(d):
    values = [int(v) for v in d["distances"]]
    _limit(values, "enter at least one distance")
    _limit(len(values) <= MAX_DISTANCES, f"at most {MAX_DISTANCES} distances")
    bb = _text(cli.cmd_pdp_bb, distances=values)
    try:
        brute = _text(cli.cmd_pdp_brute, distances=values)
    except cli.CliError as error:
        brute = f"Skipped: {error}"
    solutions, _ = cli.lab4_pdp_bb.partial_digest(values)
    return {"solutions": solutions, "text": f"Branch and bound\n{bb}\n\nBrute force\n{brute}"}


def api_motif(d):
    seqs = [cli._clean_dna(s) for s in d["seqs"]]
    _limit(len(seqs) <= 20 and all(len(s) <= 500 for s in seqs), "at most 20 sequences of 500 bases")
    length = int(d["length"])
    _limit(length <= 8, "the UI limits motif length to 8; use the CLI for longer motifs")
    text = _text(cli.cmd_motif_search, seqs=seqs, length=length)
    motifs = lab5_motif_score.greedy_motif_search(seqs, length)
    counts = lab5_motif_score.profile(motifs)
    columns = [{b: counts[b][i] for b in "ACGT"} for i in range(length)]
    return {
        "motifs": motifs,
        "columns": columns,
        "info": [lab5_motif_score.info_content(list(c.values())) for c in columns],
        "consensus": lab5_motif_score.consensus(motifs),
        "score": lab5_motif_score.score(motifs),
        "text": text,
    }


def api_rearrange(d):
    values = [int(v) for v in d["permutation"]]
    _limit(values, "enter a permutation")
    _limit(len(values) <= MAX_PERM, f"at most {MAX_PERM} elements")
    perm = cli._check_permutation(values)
    reversals = [
        {"from": i, "to": j, "state": state}
        for (i, j), state in lab7_rearrangements.simple_reversal_sort(perm)
    ]
    flips, state = [], perm
    for k in lab7_rearrangements.pancake_sort(perm):
        state = lab7_rearrangements.reverse(state, 1, k)
        flips.append({"from": 1, "to": k, "state": state})
    text = "\n\n".join(
        _text(h, permutation=values) for h in (cli.cmd_reversals, cli.cmd_pancake)
    )
    return {"start": perm, "reversals": reversals, "flips": flips, "text": text}


def api_pipeline(d):
    from biotoolkit import pipeline

    run = getattr(pipeline, "run_pipeline", None)
    _limit(run is not None, "pipeline.run_pipeline is not implemented yet")
    _limit(len(d["fasta"]) <= MAX_SEQ, f"FASTA text is longer than {MAX_SEQ} characters")
    perm = [int(v) for v in d.get("permutation") or []]
    return {
        "text": run(
            d["fasta"],
            d["enzyme"],
            cut_offset=int(d["cutOffset"]),
            motif_len=int(d["motifLen"]),
            window=int(d["window"]),
            permutation=cli._check_permutation(perm) if perm else None,
            input_label=Path(d.get("label") or "input.fasta").name,
        )
    }


ROUTES = {
    "/api/sequence": api_sequence,
    "/api/mutate": api_mutate,
    "/api/pdp": api_pdp,
    "/api/motif": api_motif,
    "/api/rearrange": api_rearrange,
    "/api/pipeline": api_pipeline,
}


class Handler(SimpleHTTPRequestHandler):
    extensions_map = {
        **SimpleHTTPRequestHandler.extensions_map,
        ".js": "text/javascript",  # some Windows registries report .js as text/plain
        ".css": "text/css",
    }

    def do_POST(self):
        route = ROUTES.get(self.path)
        if route is None:
            return self._send(404, {"error": "unknown endpoint"})
        # Requiring JSON stops other websites from posting to this local server.
        if self.headers.get_content_type() != "application/json":
            return self._send(415, {"error": "expected application/json"})
        try:
            size = int(self.headers.get("Content-Length", 0))
            _limit(0 <= size <= MAX_BODY, "request too large")
            self._send(200, route(json.loads(self.rfile.read(size))))
        except (KeyError, TypeError, AttributeError):
            self._send(400, {"error": "missing or malformed input"})
        except (ValueError, NotImplementedError) as error:
            self._send(400, {"error": str(error)})

    def _send(self, status, payload):
        body = json.dumps(payload).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def log_message(self, *args):
        pass


def main():
    parser = argparse.ArgumentParser(description="BioKit web UI")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--no-browser", action="store_true")
    args = parser.parse_args()
    server = ThreadingHTTPServer(
        ("127.0.0.1", args.port), partial(Handler, directory=str(HERE / "static"))
    )
    url = f"http://127.0.0.1:{args.port}"
    print(f"BioKit UI running at {url}  (Ctrl+C to stop)")
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
