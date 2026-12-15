"""Run the whole study, resuming from matching caches on the research drive."""
import runpy
from . import study, refine, comparison, arms

if __name__ == "__main__":
    study.RUN.mkdir(exist_ok=True, parents=True)
    for trials in (study.cases, study.controls, study.sensitivities):
        for a in trials():
            study.cached(a, generate=True)
    refine.run()
    comparison.run()
    arms.run()
    runpy.run_module("humanities.locomotion.posture", run_name="__main__")
    from .report import publish
    publish()
