"""isoComm | Discover communication changes from functional isoform usage alone.

plot-donors --panels STATS --donors SCORES --output PDF   Two-cohort interaction box plots
edge-drivers RANKED_INTERACTIONS NUMBERED_EDGES OUTPUT_STEM  Expand the scored drivers for each number
switches STUDY MECHANISM REFERENCE HYBRID OUTPUT --focal-state STATE --partner-state STATE
role-plot COMPONENTS ROLES ARCHITECTURE HYBRID OUTPUT_STEM --context STATE ROLE
hybrid-plot RANKED_INTERACTIONS OUTPUT_STEM   Plot the pooled hybrid network
drivers MECHANISM OUTPUT [--hybrid HYBRID]     Rank and plot major isoform contributions
single CATALOG_AND_COUNTS OUTPUT              One cohort without a reference arm
network STUDY.json BASELINE REFERENCE DISCOVERY OUTPUT [--condition NAME]
hybrid STUDY.json BASELINE DISCOVERY NETWORK EXPANDED OUTPUT --gates CD271 TNC
mechanism STUDY.json BASELINE REFERENCE OUTPUT   Run domain, topology and hierarchical inference
run STUDY.json OUTPUT      Build evidence, test all eligible interactions and export reports
prepare STUDY.json OUTPUT  Validate inputs, resolve coding features and write within-gene fractions
discover STUDY.json OUTPUT Test all interactions using an existing validated inventory
report OUTPUT              Render graphs and the offline explorer from frozen results
                           Render the standard hybrid circle, driver table and bars when a
                           publication_figures.json manifest is registered in OUTPUT
lookup OUTPUT NEW_DIR GENE [GENE ...]  Query genes after discovery, without changing ranks
"""

from pathlib import Path
import sys, argparse, importlib


def module(suffix):
    return importlib.import_module(
        ("." if __package__ else "") + "isoComm_" + suffix, package=__package__ or None
    )


def __getattr__(name):
    # Old overlay readers imported these utilities from the historical entry point.
    if name in (
        "require",
        "sha",
        "read",
        "save",
        "table",
        "axis",
        "labels",
        "roster",
        "KEY",
        "verify",
        "compare_scores",
        "replay",
        "snapshot",
        "source_paths",
        "check_inputs",
        "SCORE",
        "PIN",
    ):
        return getattr(module("legacy"), name)
    raise AttributeError(name)


def main():
    if len(sys.argv) > 1 and sys.argv[1] in (
        "mechanism",
        "network",
        "hybrid",
        "unpaired",
        "single",
        "drivers",
        "hybrid-plot",
        "role-plot",
        "edge-drivers",
        "switches",
    ):
        args = sys.argv
        try:
            sys.argv = [args[0] + " " + args[1], *args[2:]]
            return module(args[1].replace("-", "_")).main()
        finally:
            sys.argv = args
    if len(sys.argv) > 1 and sys.argv[1] in (
        "snapshot",
        "replay",
        "annotate",
        "render",
    ):
        print(
            "Historical fixed network overlay only. Use run for independent isoform discovery.",
            file=sys.stderr,
        )
        return module("legacy").main()
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = p.add_subparsers(dest="action", required=True)
    if sys.argv[1:2] == ["plot-donors"]:
        from altanalyze3.components.fastComm.donor_plot import add_options, render
        add_options(sub.add_parser("plot-donors"))
        return render(p.parse_args(), "isoComm")
    for action in ("run", "prepare", "discover", "report", "lookup"):
        a = sub.add_parser(action)
        if action in ("run", "prepare", "discover"):
            a.add_argument("study", type=Path)
        a.add_argument("output", type=Path)
        if action in ("report", "run"):
            a.add_argument("--publication-manifest", type=Path,
                           help="Pinned manifest for the circular network and donor box plots.")
        if action == "report":
            a.add_argument("--publication-only", action="store_true",
                           help="Render the registered publication figures from frozen inputs.")
        if action == "lookup":
            a.add_argument("new_dir", type=Path)
            a.add_argument("genes", nargs="+")
    a = p.parse_args()
    publication = None
    only_publication = getattr(a, "publication_only", False)
    if a.action in ("report", "run"):
        publication = a.publication_manifest or a.output / "publication_figures.json"
        if (only_publication or a.publication_manifest) and not publication.is_file():
            p.error(f"Publication manifest does not exist: {publication}")
        if only_publication:
            module("publication").report(publication, a.output / "figures/publication")
            return
    core = module("functional")
    base = a.output / "inventory"
    if a.action in ("prepare", "run"):
        core.inventory(a.study, base)
    if a.action in ("discover", "run"):
        core.run(a.study, base, a.output / "discovery")
    if a.action in ("report", "run"):
        module("report").report(a.output)
        if (a.output / "figures/report.json").exists():
            module("explore").export(a.output)
        if publication.is_file():
            module("publication").report(publication, a.output / "figures/publication")
    if a.action == "lookup":
        module("lookup").lookup(a.output, a.genes, a.new_dir)


if __name__ == "__main__":
    main()
