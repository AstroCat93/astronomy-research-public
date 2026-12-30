# PICASO 4.1 transmission benchmarks

How much work can be shared when only the opacity of a grey cloud changes? Does a better aerosol model improve abundance uncertainty? Can that uncertainty guide a second observation?

This directory contains three linked numerical studies. Everything here runs locally. On a single fixed quadrature workload, channel-first evaluation was **10.75× faster than direct reduction** and **1.22× faster than the native matrix baseline**. One smaller warm run favored the native matrix. The scientific checks show why that distinction matters.

![Timing, simulated coverage and additional-observation risk](evidence/overview.png)

The left panel gives one cold measurement per implementation. The middle shows 95% Wilson intervals for the fraction of 96 synthetic truths inside nominal 90% intervals. The right shows paired 95% bootstrap intervals for adaptive minus comparator loss. All five intervals cross zero.

| Result | Scope |
|---|---|
| Cold, one CPU thread, 513,825 states | Direct 4,776.09 s, native matrix 540.89 s, channel-first 444.14 s. These comparisons do not measure end-to-end retrieval performance. |
| Water coverage rose from 71/96 to 89/96 | Secondary synthetic comparison against a fixed-slope grey model. Hard model selection also reached 89/96. The primary methane comparison failed its paired test. |
| Adaptive observing failed the risk criterion | The best fixed option had lower mean simulated loss. The experiment equalized an abstract precision budget. There is no telescope-time recommendation. |

[Study and limits](STUDY.md) · [Validation record](VALIDATION.md) · [Provenance and licensing](SOURCES.md) · [Optional helper](review/README.md)

## Quick verification without external spectra

Run commands from this directory in a clean Python 3.12 environment. The audit and tests require only NumPy and SciPy. Tested versions are NumPy 2.5.5 and SciPy 1.18.1. Keep assertions enabled.

```bash
python -m pip install numpy==2.5.5 scipy==1.18.1
python -B audit.py
python -B -m unittest -v review.test_grey_channel
```

The audit verifies file digests, timing arithmetic, archived error summaries, convergence decisions, synthetic interval coverage, policy choices, loss and bootstrap intervals. It reads derived numerical evidence. It does not regenerate the original spectra. The optional `figure.py` uses Matplotlib 3.11.2 and rewrites the chart. Run it in a disposable copy because encoders can produce different file hashes.

## Regenerate the physical runs

Use a fresh writable copy on Linux x86-64 with Bash, taskset, a clean virtual environment and the [separately acquired inputs](SOURCES.md). Keep original data outside the repository. Set `INPUTS` to the directory containing those files. The scripts make no network requests. Full simulations take appreciable time and disk space.

```bash
python -m pip install -r requirements.txt
bash run.sh all "$INPUTS"
bash run.sh stock
bash run.sh repeat
bash run.sh family-tests
bash run.sh design-tests
```

Use `core` in place of `all` to omit the extended grid and both design commands. The stock step generates six spectra, checks the new helper against the installed package, and compares 60 real-data log likelihoods. The repeat uses 3 × 5 × 7 × 65 quadrature nodes and all wavelengths, channels, prior bounds and masks of the original timing run. It writes timing and parity records into `work/paired/repeat/`. The optional environment variable `CPU` selects an allowed CPU for single-process runs. Allow at least 4 GiB of free RAM for the timing study. The extended design needs substantially more.

### Long runs

After `all` and `stock`, run only the experiments needed. The full timing run and the 64-case qualification are separate. The family and design commands include their own control tests. The original study used one thread per worker. The design driver uses up to four worker CPUs, with two memory-intensive jobs overlapping. Use a roomy host for it, preferably at least 16 GiB RAM and 15 GiB free disk. See [validation](VALIDATION.md) before launching.

```bash
bash run.sh full
bash run.sh qualification
python -B audit.py --qualification work/qualification.json

bash run.sh family
python -B export_evidence.py family work/family.json
python -B audit.py --family work/family.json

bash run.sh design
python -B export_evidence.py design work/design.json
python -B audit.py --design work/design.json
```

Each audit override replaces only its named evidence block. For the full run inspect `work/paired/full/parity.json` and the three timing records directly. Use fresh copies for independent regenerations. The historical feasibility gates include host-specific runtime cutoffs. See [limits](VALIDATION.md) if they fail. No speed criterion is imposed on a reader's machine.

## Layout

- `prepare.py` checks reference files and both physical axes, and verifies the database by reading it back.
- `posterior/`, `converge/`, `compare.py` and `stock.py` implement the timing and convergence experiments. The smaller supporting modules assemble the common atmospheric state.
- `mix/` and `prospect/` contain separate locally frozen designs, simulation code and numerical checks. They share no held atmospheres.
- `evidence/` contains aggregate performance records and compact case-level simulation summaries. No measured spectrum, opacity payload, package wheel or upstream repository is bundled.
- `review/` is a separately tested, opt-in integration helper and an add-only Git patch. The full study harness is outside the patch.

The study code is distributed under [GPL version 3](LICENSE) in this directory. PICASO is an external dependency by Natasha E. Batalha and contributors. Refer to [the provenance manifest](SOURCES.md) before reuse. This is an independent computational study and carries no upstream endorsement.

## Credit and reuse

The study software, helper, tests and corresponding GPL-covered material remain under [GPL-3.0-only](LICENSE). The new MIT grant for other directories does not apply here. Only original narrative prose independent of GPL-covered material is offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) where rights permit. Credit *Astronomy Research*, name Nathan Durfee as project curator, link the source and license, and indicate changes. No new rights are asserted over third-party wording, data, charts or upstream works. Retain [all source credits and notices](SOURCES.md).
