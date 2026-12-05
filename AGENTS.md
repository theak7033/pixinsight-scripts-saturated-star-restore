# Agent instructions — pixinsight-scripts-saturated-star-restore

Read this first. It is the brief for any agent (Claude, Codex, etc.) working in this repo.

## What this is

A PixInsight script, **SaturatedStarRestore**, that rebuilds clipped star cores in a linear
image: it finds flat-topped stars per channel, fits one Moffat shape per star to the
unsaturated pixels of all channels and replaces the core with the model, then rescales the image into [0, 1]. Background and numbers: [README.md](README.md).

Sister repos with the same layout:
https://github.com/theak7033/pixinsight-scripts-mtf-recovery (PixInsight facts verified on the
owner's machine, see its AGENTS.md "Status") and
https://github.com/theak7033/pixinsight-scripts-dualband-split.

## Status

- 2026-12-05: v0.1.5. Preview mode rebuilds only the brightest clipped star in the preview
  (`onlyBrightest`, largest core) and opens two plot windows, before/after cross-sections
  (`crossSection`, `niceStep` in the math block; `showProfilePlot` draws with `Bitmap`,
  `Graphics`, `Pen`, `Font` and `Image.blend` into an 8-bit RGB window). Drawing APIs are
  unverified in PixInsight.
- 2026-12-05: v0.1.4. Soft highlight compression removed at the owner's request; the only
  output is the linear rescale by the brightest rebuilt peak (`finishChannels( chans, N )`).
- 2026-12-05: v0.1.3, from the owner's first debug dump (6210×4123 OSC stack, star at
  2961,1886, clipped to r≈10–12 px, clip 0.91–0.93). 0.1.2 fitted the far wings (r 15–35),
  which follow a power-law halo (~r^-3); the Moffat matched it with FWHM 0.5 (bound) and
  beta 1.6, giving peaks of 6000–8000 and, after soft compression, a flat disk with a spike.
  Fix: auto ring max(8, 0.6·rCore) instead of max(8, 1.5·rCore); per-channel samples (own
  linearity limit, own core + `dilate`), so each channel's shoulder is used; `dilate` default
  1. Same dump refitted: FWHM 8.1, beta 2.1, peaks 13/18/22, smooth monotonic bell joining
  the data at r≈12. Tests: peak spread over 20 noise seeds, halo-star regression (both fail
  on 0.1.2).
- 2026-12-05: v0.1.2. 0.1.1 gave the right colour but the owner reports a wrong star profile.
  Added debug mode: a **preview** selected in the view list processes only stars centred in it
  and writes a JSON dump (crops, region, samples, fits, result) to `params.debugDir`
  (default `debug/` next to the script, git-ignored and kept out of the package).
  `tools/debugstar.js` prints radial profiles and can `--refit` the saved crop with other
  parameters. Unverified in PixInsight: `#__FILE__`, `View.isPreview`,
  `ImageWindow.previewRect`, `ViewList.getAll`, `File.writeTextFile`, `GetDirectoryDialog`.
  Synthetic finding: the per-star FWHM/beta fit is degenerate when the core is large
  (true FWHM 4 / beta 2.6 / peak 20 fitted as 3.69 / 2.52 / 26.5); a fixed shape is exact.
- 2026-12-05: v0.1.1. First try in PixInsight (owner's RGB stack) gave a red centre, magenta
  ring and blue halo: 0.1.0 fitted every channel on its own, so each channel extrapolated a
  different peak. Now one shape per star for all channels (`fitMoffat` takes one sample set
  per channel, own A/B each), merged core region, unclipped channels contribute their core
  and keep their data. Colour tests in `tools/selftest.js` cover this.
- 2026-12-05: v0.1.0 written. Detection, Moffat fit, core replacement and both highlight
  modes are covered by `tools/test.sh` on synthetic fields. **Not yet run inside
  PixInsight**: dialog, image I/O and metadata copy are untested.
- Unverified PixInsight fact: bulk `Image.getSamples` / `setSamples` with a `Float32Array`.
  `readChannel` / `writeChannel` spot-check four pixels with `image.sample()` and fall back to
  plain Arrays. Record here which path runs once the owner has tried it.
- Speed on a full-size stack is unknown (pure JS fit, ~0.1 s per star on the test machine).

## Layout

```
src/scripts/SaturatedStarRestore/SaturatedStarRestore.js   the single self-contained script
tools/selftest.js        directive checks, parse check, tests of the portable math block
tools/debugstar.js       radial profiles and refits from a debug dump (Node)
tools/test.sh            runs selftest with Node, or macOS jsc when Node is absent
tools/build-package.sh   zips src/scripts into repository/ and updates repository/updates.xri
repository/              update repository served from main: package zip + updates.xri
docs/images/             README figures and screenshots
```

## Commands

```bash
tools/test.sh                    # after every change
tools/build-package.sh 0.2.0     # release time only: then commit repository/ and push to main
```

## Hard rules for the script (PixInsight 1.9.4+, V8 engine)

Same as the sister repos; `tools/selftest.js` checks the ones marked ✓.

- ✓ `#engine v8` is the literal first line. ✓ `#feature-id` is `Id : Category > Label`.
  ✓ `#feature-info` is one line, no `\` continuation.
- ✓ **Never write `//` inside a regex literal**: PixInsight's preprocessor strips it.
- Call `CoreApplication.ensureMinimumVersion( 1, 9, 4 )` right after the directives.
- One self-contained file: no `#include` of project files. Include the `<pjsr/*.jsh>` header
  for every constant family used (`TextAlign_*`, `StdIcon_*`, ...).
- ✓ **Never include `<pjsr/Sizer.jsh>` or `<pjsr/NumericControl.jsh>`**: under V8 the sizers
  and `NumericControl` are built in, and the headers fail with "Identifier 'HorizontalSizer'
  has already been declared" (seen 2026-11-30 on the owner's PC).
- ✓ Dialogs: `var D = class extends Dialog { constructor() { super(); ... } }`. The old
  `this.__base__ = Dialog` idiom throws under V8.
- A new `ImageWindow` has no keywords and no properties: copy them with
  `win.keywords = src.keywords` and `win.copyAstrometricSolution( src )` (`copyMetadata`).
- `NumericControl.setValue` / `ComboBox.currentItem` set from code fire no events.
- Top-level `try/catch` logs `e && e.message ? e.message : String( e )`.
- All engine-free math lives between the `BEGIN/END portable star math` markers and
  uses no PixInsight globals. `tools/selftest.js` extracts exactly that block: add a test
  for every function added to it and export the name in the extraction list.

## Testing

- `tools/test.sh` covers syntax, directives and the math block only.
- GUI, process calls and image I/O can only be tested **inside PixInsight**, by the owner.
  Never report those as working from the self-test alone; say what was and was not run.
- On Windows set `git config core.autocrlf false` in the clone, or CRLF checkouts fail the
  `#engine v8` first-line test.

## Conventions

- 3-space indent and spaced parentheses, as in the sister repo.
- Never commit image data (`*.xisf`, `*.fits`, `*.tif`); use synthetic test images.
- The GitHub token lives outside the repo; never write it into git config, scripts or docs.
- Commit or push only when the owner asks.
