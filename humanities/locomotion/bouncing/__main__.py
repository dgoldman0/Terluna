"""Run the comparison from the worktree root, resuming from the raw cache."""
from .duration import trials
from .report import publish
from .study import RUN, cached

if __name__ == "__main__":
    RUN.mkdir(exist_ok=True, parents=True)
    for _, run in trials():
        cached(run, generate=True)
    publish()
