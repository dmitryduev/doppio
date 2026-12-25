# Inspect a field in an MCP App or offline

Use [crema](../crates/doppio-tui/README.md#images-and-positions) to make a
local snapshot. The figure below shows the public [MOJAVE BL Lac check](DECONVOLUTION.md#public-data-check).
The point fit uses the original visibilities. The bright core, the jet and
the beam all affect where a peak appears.

```sh
crema --image 2200+420.u.2019_06_13.uvf --cell 0.1 --deconvolve clean \
  --threshold 0.003 --iterations 1000 --export-view field.json
python tools/image_view.py field.json --html field.html
```

Open the HTML file locally. The standalone export uses Python 3.11 or later
and its standard library. No server, CDN or network access is needed.

![BL Lac, June 2019. Interactive sky map, visibility fit and an east–west intensity profile](benchmarks/crema-image.png)

Switch between the **restored image**, **residual**, **model**, **dirty map**
and **dirty beam**. Without deconvolution the last two are available. Use
the pointer or focus the image and press the arrow keys for a pixel value.
The intensity profile follows the selected row. Zoom around a pixel with
**+** or **−** and click the zoom level to reset. The color scale is
symmetric about zero. Blue is negative and gold is positive. Asinh scaling
makes faint emission visible. Read quantitative results from the numbers.

### What a position is relative to

A phase-referenced position is relative to its calibrator, and an error in the
calibrator's coordinates moves it by as much. `crema`, the page and
the assistant's report name the calibrator next to the position. The name comes from the
UVFITS files of `doppio phaseref -o` (`PHSREF` in the header). For any other file
the viewers say `reference not recorded`. Read the warnings before quoting a position.

### Before sharing a snapshot

Check the source name, fitted position and image values. Anyone with the file can
read them. Use a fresh file name for each export. The snapshot and the HTML page
are self-contained, and their contents can be sensitive even without the original
visibility file. On Unix the exporter creates each file with owner-only permissions.

## Connect an assistant

Configure a local stdio server in [Claude Code](https://code.claude.com/docs/en/mcp)
or [Codex](https://developers.openai.com/codex/mcp/) with the command `uv`
and these arguments, substituting absolute paths.

```json
["run", "--script", "/checkout/tools/image_view.py", "/observations/field.json"]
```

The first run of `uv` needs the pinned MCP SDK in its cache or access to
install it. With the SDK already installed, run the script directly with
that environment's Python. Ask the assistant to call `inspect_image` and
compare the east and north offsets, Fisher errors and scan bootstrap
errors. A host implementing [MCP Apps](https://modelcontextprotocol.io/extensions/apps/overview)
can render `ui://crema/image.html`. A text-only host receives the fit, map
statistics and warnings. Use the HTML export if the client lacks inline
Apps support.

The server reads the one named regular file at startup. Its only tool takes
no arguments. It cannot change the selected observation or write files.
The assistant receives the compact report and the host also receives the
single-precision pixel arrays in tool-result metadata. The snapshot and HTML
contain actual observation data. Share them and connect a host only where
those data may be disclosed. Choose a fresh output name. For larger fields
select up to 512 pixels per side and adjust the cell size within the
sampling limit. Use FITS output from `doppio image` for analysis.
