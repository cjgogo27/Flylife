"""OpenEvolve evaluator that parses a literal POLICY without executing its code.

The model can propose only seven bounded weights. Labels and checks stay here.
"""
import ast
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from longevity.engine import evaluate_policy, integrity_checks, validate_policy


def read_policy(program_path):
    path = Path(program_path)
    if path.stat().st_size > 16384:
        raise ValueError("Policy source must be at most 16 KiB")
    tree = ast.parse(path.read_text(encoding="utf-8"))
    # A docstring and one literal assignment are the entire allowed program.
    statements = list(tree.body)
    if statements and isinstance(statements[0], ast.Expr) and isinstance(statements[0].value, ast.Constant) and isinstance(statements[0].value.value, str):
        statements.pop(0)
    if len(statements) != 1 or not isinstance(statements[0], ast.Assign):
        raise ValueError("Only one POLICY literal assignment is allowed")
    node = statements[0]
    if len(node.targets) != 1 or not isinstance(node.targets[0], ast.Name) or node.targets[0].id != "POLICY":
        raise ValueError("Expected POLICY assignment")
    return validate_policy(ast.literal_eval(node.value))


def evaluate(program_path):
    try:
        policy = read_policy(program_path)
        checks = integrity_checks(policy)
        metrics = evaluate_policy(policy, "dev")
        train = evaluate_policy(policy, "train")
        return {"combined_score": metrics["score"] if checks["passed"] else 0.0, "pairwise_accuracy": metrics["pairwise_accuracy"], "train_score": train["score"], "integrity_passed": float(checks["passed"])}
    except (ValueError, TypeError, SyntaxError, OSError, RecursionError):
        return {"combined_score": 0.0, "pairwise_accuracy": 0.0, "train_score": 0.0, "integrity_passed": 0.0}


if __name__ == "__main__":
    import json
    print(json.dumps(evaluate(sys.argv[1]), indent=2))
