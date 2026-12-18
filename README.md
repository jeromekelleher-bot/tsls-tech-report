# tsls technical report

A technical report on [tsls](https://github.com/tskit-dev/tsls), covering
Li and Stephens inference on tree sequences, statistical accuracy and
computational scaling.

The project is at the planning stage. Start with the [work plan](PLAN.md)
for the paper outline, input inventory and current progress. The
[experimental protocol](PROTOCOL.md) defines the comparisons. Contributors
should read the [agent instructions](AGENTS.md) before starting work.

The intended paper build uses committed CSVs in `plot_data/`. Large inputs,
intermediate files and raw outputs stay in the ignored `data/` directory.
Dataset preparation and experimental runs will be separate from rendering.
