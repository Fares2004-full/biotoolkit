"""TODO (REPL owner) — interactive REPL.  Entry point: main()  (console script `biotoolkit`).

WHAT TO BUILD
  * Prompt "biotoolkit> ", loop until `quit` / EOF (Ctrl-D).
  * Built-in commands:  help | help <name> | ls | set <name> = <expr> | quit
      help        -> list commands + one-line description of every registered function
      help <name> -> signature (inspect.signature) + docstring
      ls          -> variables in the current session
      set x = ... -> evaluate expression, store result
  * Expressions: function calls on registered functions, string/number/list/tuple/dict literals,
    session variables, negative numbers.  Example:  sites = find_sites(seq, "GAATTC")
  * Also register `pipeline(...)`, which calls pipeline.run_pipeline / generate_report_file.

SECURITY (mandatory)
  * Explicit allowlist REGISTRY of functions from lab1..lab7. NO builtin eval/exec.
  * Suggested: parse with `ast.parse(text, mode="eval")` and walk only allowed node types
    (Call, Name, Constant, List, Tuple, Dict, UnaryOp). Reject attribute access, imports, lambdas.

RULES
  * Errors are printed as messages (unknown name, wrong args, NotImplementedError) — never crash the loop.
  * Keep logic testable: a Repl class with execute(line) -> str, and main() only does input()/print().
  * No algorithm logic here; only call the lab modules.
"""
