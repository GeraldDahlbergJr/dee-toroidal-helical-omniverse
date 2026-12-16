"""Run one isolated solve using the frozen driver and a named coefficient."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "run44"))
import solve

original = solve.variant
factors = {"plus":1.01, "minus":0.99, "smallplus":1.001, "smallminus":0.999, "coupled":1.01}


def variant(case):
    if case == "control":
        return original(case)
    source = original("radial")
    if source.count("1.01*v") != 1:
        raise ValueError("Unexpected radial stencil")
    source = source.replace("1.01*v", f"{factors[case]}*v")
    if case == "coupled":
        anchor = "u=np.ones(self.size)"
        if source.count(anchor) != 1:
            raise ValueError("Unexpected initial data")
        source = source.replace(anchor, anchor + """
        u.reshape(self.shape)[0] += 1e-6
        u.reshape(self.shape)[-1] -= 1e-6""")
    return source


if __name__ == "__main__":
    case, n, dest = sys.argv[1:]
    solve.variant = variant
    solve.run(case, int(n), Path(dest))
