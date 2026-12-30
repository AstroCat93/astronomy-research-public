# Maintainer handoff

**Status** — research snapshot 1.0, 30 December 2026. The supported claim is a modest, conditional gain on faint fixed-trajectory injections in five Catalina fields. Keep the [study note](../STUDY.md), [checks](checks.md) and [negative outcomes](followups.md) together. The later methods did not qualify for deployment. There is no object announcement.

## Integrate as a directory

1. Preserve the [MIT software notice, CC BY 4.0 prose terms and survey credits](../LICENSE.md) with the study. Keep third-party material and data outside the new grants. No endorsement by the surveys is implied.
2. Add only the distributed `catalina/` tree, for example under `studies/`. Keep UTF-8 and LF endings, especially for CSV and Markdown. The manifest covers bytes from the directory root. Moving the whole tree preserves relative links.
3. Run the three commands in the [README](../README.md) from the relocated directory on Python 3.12. For a change to a numerical routine, also compare `--full --json` with the archived version. Keep the tests independent of the working directory, network and external survey files.
4. A successful release replay reports 21/21 transfer checks, alongside 1/6, 31/33, 31/40 and 13/16 in the other checklists. A failed scientific requirement is expected. Investigate any changed classification, cutoff or split before versioning.

## Changes requiring a new result

Treat the present control fields as consumed. Any new detector, different stationary reference, altered selection or new acceptance threshold needs its own development data and genuinely disjoint held fields. For a broader claim, specify the full trial count, false-trigger target by background type, and two-night position coverage before seeing new outcomes. Preserve the original version when reporting an update.

The package reproduces the main calculation from template products. Independent verification from the parent detectors would also need image preparation, the original sampling geometry, calibration inputs and image-level masks. These are outside this package. Keep full images, location data, observing or submission material and private work logs outside this directory. Package checksums cover the included files, not arbitrary later additions.
