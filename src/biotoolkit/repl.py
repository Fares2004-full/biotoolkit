import ast
import inspect
import re

from biotoolkit import lab1_dna, lab2_ops, lab3_pdp_brute, lab4_pdp_bb
from biotoolkit import lab5_motif_score, lab6_motif_search, lab7_rearrangements

PROMPT = "biotoolkit> "

_LAB_FUNCTIONS = {
    lab1_dna: ["complement", "reverse_complement", "gc_content", "hydrogen_bonds",
               "is_palindromic_site", "find_sites", "most_gc_rich_window",
               "parse_fasta", "storage_mb"],
    lab2_ops: ["transcribe", "translate", "classify", "pcr_copies", "cycles_needed",
               "digest", "copy_sequential", "copy_doubling"],
    lab3_pdp_brute: ["delta_multiset", "n_from_len", "brute_force_pdp", "mirror"],
    lab4_pdp_bb: ["distances", "partial_digest", "spdp"],
    lab5_motif_score: ["profile", "consensus", "score", "info_content", "consensus_score",
                       "windows", "greedy_motif_search", "brute_force_motif"],
    lab6_motif_search: ["hamming", "total_distance", "brute_force_median",
                        "nearest_windows", "median_string_bb"],
    lab7_rearrangements: ["reverse", "simple_reversal_sort", "bfs_distances", "pancake_sort"],
}


def pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20,
             permutation=None, input_label="input.fasta"):
    """Run the complete six-stage analysis and return the report text."""
    from biotoolkit import pipeline as _pipeline
    run = getattr(_pipeline, "run_pipeline", None)
    if run is None:
        raise NotImplementedError("pipeline.run_pipeline is not implemented yet")
    return run(fasta_text, enzyme, cut_offset=cut_offset, motif_len=motif_len,
               window=window, permutation=permutation, input_label=input_label)


def _build_registry():
    registry = {}
    for module, names in _LAB_FUNCTIONS.items():
        for name in names:
            registry[name] = getattr(module, name)
    registry["pipeline"] = pipeline
    return registry


REGISTRY = _build_registry()

BUILTIN_HELP = [
    ("help", "list commands and functions"),
    ("help <name>", "show a function's signature and documentation"),
    ("ls", "list variables in the current session"),
    ("set <name> = <expr>", "evaluate an expression and store the result"),
    ("quit", "exit the REPL"),
]


class ReplError(Exception):
    """User-facing REPL error."""


class Repl:
    """Testable REPL core: execute(line) -> str."""

    def __init__(self):
        self.variables = {}
        self.done = False

    
    def _eval(self, node):
        if isinstance(node, ast.Expression):
            return self._eval(node.body)
        if isinstance(node, ast.Constant):
            if isinstance(node.value, (str, int, float, bool)) or node.value is None:
                return node.value
            raise ReplError("unsupported literal")
        if isinstance(node, ast.Name):
            if node.id in self.variables:
                return self.variables[node.id]
            if node.id in REGISTRY:
                raise ReplError(f"'{node.id}' is a function; call it like {node.id}(...)")
            raise ReplError(f"unknown name: {node.id}")
        if isinstance(node, ast.List):
            return [self._eval(e) for e in node.elts]
        if isinstance(node, ast.Tuple):
            return tuple(self._eval(e) for e in node.elts)
        if isinstance(node, ast.Dict):
            if any(k is None for k in node.keys):
                raise ReplError("dict unpacking is not allowed")
            return {self._eval(k): self._eval(v) for k, v in zip(node.keys, node.values)}
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value = self._eval(node.operand)
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise ReplError("unary +/- needs a number")
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.Call):
            if not isinstance(node.func, ast.Name):
                raise ReplError("only calls to registered functions are allowed")
            func = REGISTRY.get(node.func.id)
            if func is None:
                raise ReplError(f"unknown function: {node.func.id}")
            if any(isinstance(a, ast.Starred) for a in node.args) or any(k.arg is None for k in node.keywords):
                raise ReplError("argument unpacking is not allowed")
            args = [self._eval(a) for a in node.args]
            kwargs = {k.arg: self._eval(k.value) for k in node.keywords}
            try:
                return func(*args, **kwargs)
            except TypeError as error:
                raise ReplError(f"wrong arguments for {node.func.id}{inspect.signature(func)}: {error}")
        raise ReplError(f"not allowed in expressions: {type(node).__name__}")

    def evaluate(self, text):
        try:
            tree = ast.parse(text.strip(), mode="eval")
        except SyntaxError as error:
            raise ReplError(f"syntax error: {error.msg}")
        return self._eval(tree)

    
    def _help(self, name=None):
        if not name:
            lines = ["Commands:"]
            lines += [f"  {cmd:<22} {desc}" for cmd, desc in BUILTIN_HELP]
            lines.append("Functions:")
            for fname in sorted(REGISTRY):
                doc = inspect.getdoc(REGISTRY[fname])
                first = doc.splitlines()[0] if doc else "(no description)"
                lines.append(f"  {fname:<22} {first}")
            return "\n".join(lines)
        func = REGISTRY.get(name)
        if func is None:
            raise ReplError(f"unknown function: {name}")
        doc = inspect.getdoc(func) or "(no documentation)"
        return f"{name}{inspect.signature(func)}\n{doc}"

    def _ls(self):
        if not self.variables:
            return "(no variables)"
        return "\n".join(f"{k} = {v!r}" for k, v in sorted(self.variables.items()))

    @staticmethod
    def _format(value):
        if value is None:
            return ""
        if isinstance(value, str) and "\n" in value:
            return value
        return repr(value)

    def _assign(self, name, expr):
        if not name.isidentifier():
            raise ReplError(f"invalid variable name: {name!r}")
        if name in REGISTRY or name in ("help", "ls", "set", "quit", "exit"):
            raise ReplError(f"'{name}' is reserved")
        value = self.evaluate(expr)
        self.variables[name] = value
        return f"{name} = {value!r}" if not (isinstance(value, str) and len(value) > 200) else f"{name} stored ({len(value)} characters)"

    def execute(self, line):
        """Run one line and return the text to print (never raises)."""
        line = line.strip()
        if not line:
            return ""
        try:
            word, _, rest = line.partition(" ")
            rest = rest.strip()
            if line in ("quit", "exit"):
                self.done = True
                return ""
            if word == "help" and len(rest.split()) <= 1:
                return self._help(rest or None)
            if line == "ls":
                return self._ls()
            if word == "set":
                name, eq, expr = rest.partition("=")
                if not eq or not expr.strip():
                    raise ReplError("usage: set <name> = <expr>")
                return self._assign(name.strip(), expr)
            match = re.match(r"^([A-Za-z_]\w*)\s*=(?!=)\s*(.+)$", line)
            if match:
                return self._assign(match.group(1), match.group(2))
            return self._format(self.evaluate(line))
        except ReplError as error:
            return f"Error: {error}"
        except NotImplementedError as error:
            return f"Error: not implemented yet ({error})"
        except Exception as error:  
            return f"Error: {type(error).__name__}: {error}"


def main(argv=None):
    repl = Repl()
    print("BioKit REPL - type 'help' for commands, 'quit' to exit.")
    while not repl.done:
        try:
            line = input(PROMPT)
        except EOFError:
            print()
            break
        except KeyboardInterrupt:
            print()
            continue
        output = repl.execute(line)
        if output:
            print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())