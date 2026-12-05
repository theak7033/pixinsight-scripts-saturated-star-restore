# pixinsight-scripts-saturated-star-restore

**SaturatedStarRestore** — a PixInsight script that rebuilds clipped (saturated) star cores in
a **linear** image. Each flat-topped core is replaced by a Moffat profile fitted to the
unsaturated wings of the same star, so bright stars get a rounded, natural core and their
true colour back.

Status: **v0.1.5, first runs inside PixInsight under way.** The detection, fitting and highlight
math is covered by `tools/test.sh` on synthetic star fields; the dialog and image I/O follow
the rules verified in [pixinsight-scripts-mtf-recovery](https://github.com/theak7033/pixinsight-scripts-mtf-recovery),
but have not been tried on a real image yet.

Requires PixInsight 1.9.4 or newer (V8 JavaScript engine).

## Why it works

A star's light falls off in a predictable way. A Moffat profile

```
I(r) = A · (1 + r²/α²)^(−β) + B        α = FWHM / (2·√(2^(1/β) − 1))
```

describes it well, both the core and the wings. When the sensor clips, only the top of the
profile is lost: the wings are still linear and still carry the shape. Fitting the model to
the wings and extrapolating inwards gives the missing core.

A star has one PSF in every channel; only its brightness differs. The script therefore fits
**one shape per star for all channels together** and gives each channel only its own
amplitude and background, so the rebuilt core has the colour of the star's wings.

1. **Finds bright blobs** per channel: pixels above *Detection level × channel max*, grouped
   with 8-connectivity.
2. **Keeps the clipped ones**: a star is clipped in a channel when at least *Min plateau
   pixels* lie within *Plateau tolerance* of its own peak. A normal star has a pointed top; a
   clipped one is flat. Using each star's own peak, not 1.0, also catches stars whose clip
   level was lowered by flat-field division or colour calibration.
3. **Marks the untrusted core**: pixels above *Linearity limit × clip level* (the sensor is
   already non-linear near full well). The cores of all channels are merged into one region
   per star and grown by *Core growth* pixels.
4. **Collects samples per channel** from a ring around the core (auto width:
   max(8 px, 0.6 × core radius)). A channel uses every pixel that is valid *in that channel*:
   below its own linearity limit and more than *Core growth* pixels from its own clipped core.
   So the steep shoulder just outside each channel's plateau, which fixes the shape best,
   is always used, and a channel that is not clipped contributes its core too. The ring is
   kept narrow on purpose: farther out, bright stars have a power-law halo (scattering,
   seeing) that a Moffat can only match with a needle-sharp core. Other stars are excluded.
5. **Fits** centre, FWHM and β shared by all channels, with A and B per channel solved
   exactly by linear least squares for every trial shape, so Nelder-Mead only searches the
   shape (or only the centre with a fixed shape). Channels are weighted by their residual
   noise; residuals beyond 3σ (neighbour stars, diffraction spikes) are rejected and the
   fit is repeated.
6. **Rebuilds the core** in the clipped channels: every core pixel becomes
   `max(original, model)`, so nothing is made darker. Unclipped channels keep their own
   data. A star whose fit does not reach the clip level of a clipped channel is skipped and
   logged.

## Why the whole image gets darker

The rebuilt peaks are above the old maximum, so the whole image is divided by the brightest
rebuilt peak to fit [0, 1] again. The data is linear, so this changes no ratios: stars keep
their true relative brightness and colour, and you stretch afterwards anyway; the 32-bit
float output keeps the precision. A star rebuilt ×20 makes the image 20× darker, so expect a
stronger stretch.

The true peak of a heavily clipped star is an extrapolation. Over 20 noise realisations of
synthetic stars, 80 % of the rebuilt peaks land within 0.82–1.29× the truth for stars
clipped ×10 to ×200; with the correct fixed shape a ×40 star comes back within 2 %.

## Install

Pick **one** of the two ways below. Using both puts SaturatedStarRestore in the Script menu
twice.

### A. From the update repository (easiest — no download)

1. In PixInsight: **Resources → Updates → Manage Repositories**, click **Add**, and enter
   ```
   https://raw.githubusercontent.com/theak7033/pixinsight-scripts-saturated-star-restore/main/repository/
   ```
   then **OK**.
2. **Resources → Updates → Check for Updates**. *SaturatedStarRestore* is listed; keep it
   ticked and click **Apply**.
3. Let PixInsight restart. The script is under **Script → Utilities → SaturatedStarRestore**.

The repository's manifest carries a placeholder signature, as many community repositories
do; current PixInsight builds install it anyway. If yours refuses it, use way B.

### B. From the files, via Feature Scripts

1. Clone the repository, or download it from GitHub (**Code → Download ZIP**) and unzip it:
   ```bash
   git clone https://github.com/theak7033/pixinsight-scripts-saturated-star-restore.git
   ```
   On Windows run `git config core.autocrlf false` in the clone, then `git checkout -- .`
   (the script runs either way; the tests need LF).
2. In PixInsight open **Script → Feature Scripts…**, click **Add**, select the repository's
   `src/scripts` folder and click **Select Folder**, then **OK** and **Done**.

### Or: run it once without installing anything

**Script → Execute Script File…**, then pick
`src/scripts/SaturatedStarRestore/SaturatedStarRestore.js`.

## Use

1. Open a **linear** image: integrated, not stretched. Colour calibration is fine. On a
   stretched image the wing shape is distorted and the fit is wrong.
2. Run the script, tick *Also create a mask of replaced pixels* the first time, click **OK**.
3. A new image `<image>_restored` appears (32-bit float, FITS header and plate solution
   copied); the original is untouched. The console lists every star with its FWHM, β and
   rebuilt peak per channel.

Tuning:

- Clipped stars missed: raise *Plateau tolerance* or lower *Min plateau pixels*. Stacks with
  dithering and rejection often have slightly rounded "mesa" tops rather than flat ones.
- Normal bright stars caught: lower *Plateau tolerance* or raise *Min plateau pixels*.
- Noisy or odd fits: switch *Profile shape* to *Fixed FWHM and beta* and enter values
  measured with **DynamicPSF** on unclipped stars of the same image.
- Dark ring or step at the core edge: raise *Core growth* or lower *Linearity limit*.

### Debugging one star

1. Draw a **preview** around a clipped star (Alt+N, or the New Preview mode).
2. Run the script and pick that preview in the view list instead of the main image.
3. Only the **brightest** clipped star centred inside the preview (the one with the largest
   clipped core) is rebuilt; the rest of the image is still used for detection and scaling.
4. Two plot windows open, `<image>_profile_before` and `<image>_profile_after`: a horizontal
   cross-section through the fitted centre, one curve per channel, X = distance from the
   centre in pixels, Y = brightness in the original linear units (before the final rescale).
   The "after" title also shows the fitted FWHM and beta.
5. A JSON file is written to the *Debug folder* (default: `debug` next to the script) and
   its path is printed in the console.

The file holds, per star, the original pixels around it in every channel, the replaced
region, the samples each channel contributed to the fit, the first and final fit, the
rebuilt pixels and the final output. Print radial profiles with

```bash
node tools/debugstar.js <file.json>
node tools/debugstar.js <file.json> --refit shapeMode=1 fixedFWHM=3.2 fixedBeta=2.8
```

`--refit` reruns the restore on the saved pixels with the saved parameters, or with the ones
given, so a change can be tried on the real star without PixInsight.

### Limits

- The model is round. Elongated stars get a round core.
- Diffraction spikes are rejected from the fit, so the rebuilt core has no spike in it.
- A star clipped in only one channel is rebuilt in that channel only; its colour comes from
  the other channels' data and the wings.
- Blooming columns (CCD) are not modelled.

## Development

```bash
tools/test.sh
node tools/debugstar.js <debug.json> [--refit] [param=value ...]
```

`test.sh` checks the script's directives, parses it, and tests the portable math block on synthetic
star fields (detection, peak recovery, no darkening, mask, output scaling, star colour
with all, one or unevenly clipped channels, no colour fringe), with Node.js if installed or the `jsc` shell that ships with macOS. See
[AGENTS.md](AGENTS.md) for conventions.

### Releasing a new version

```bash
tools/build-package.sh 0.2.0
```

Runs the tests, zips `src/scripts` into `repository/SaturatedStarRestore-0.2.0.zip`, removes
the older zip, and writes the new file name, sha1 and date into `repository/updates.xri`.
Commit `repository/` and push to `main`; everyone who added the repository URL gets the
update through **Check for Updates**. Always use a new version number.
