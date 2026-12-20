# Affogato on a terminal or in an MCP App

`doppio fx` and `doppio correlate fx` run the same correlator. For a terminal use [`--live -o fx.json`](CORRELATOR.md#watch-a-correlation). For a notebook use [`doppio.fx`](PYTHON.md#correlating-recordings). Add `--events events.jsonl` or `events="events.jsonl"` to feed the viewer. Use a fresh file per run.

## Offline in a browser

Run from the checkout with Python 3.11 or later. The offline export uses the standard library.

```sh
python tools/affogato.py ../results/events.jsonl --html ../results/monitor.html
```

Open the HTML file locally. Hover, touch or focus the plot and use the arrow keys to inspect the complex bins. Home and End select the edges. Escape returns to the peak. The export freezes the latest complete record and embeds it in the file. Treat the file as observation data.

![Browser export of the N24L2 outer LL product on Cm–De](benchmarks/affogato-monitor-ui.png)

*Outer LL with Doppio's own delays and zero clocks on the CPU: SNR 45.96 at lag +1 in 4.24 s for two seconds of data. The export is of [the run in the terminal picture](USE-CASES.md#correlate-and-watch-the-fringe). With CALC delays and [CPU reference correction](N24L2-REFERENCE.md) the same product gives 30.357403 and matches SFXC to seven digits.*

## In a local MCP client

Use the command `uv` and the following arguments for a local stdio server, substituting absolute paths. The first launch installs the pinned Python MCP SDK into an isolated environment. No listening socket is needed.

```json
["run", "--script", "/absolute/path/to/tools/affogato.py", "/absolute/path/to/events.jsonl"]
```

Ask the host to call `correlation_status`. The server reads only the configured event log. There are no tool arguments for paths or commands. It cannot launch a correlation, access recording files through the tool or change a station clock. The caller receives observation labels, backend, frequency setup, progress, SNR, lag and the latest displayed baseline. The UI also receives spectral samples in tool-result metadata. Check the host's data policy before connecting a private run.

The server advertises the [MCP Apps](https://modelcontextprotocol.io/extensions/apps/overview) resource `ui://affogato/monitor.html`. A host that renders Apps can display the interactive panel. With server tool calls enabled in the iframe, it refreshes every second until the last integration. Other hosts can call the tool again or use the offline export. A working stdio connection alone does not guarantee an inline panel in a terminal. See [Claude Code MCP](https://code.claude.com/docs/en/mcp) and [Codex MCP](https://developers.openai.com/codex/mcp/).

## Reading the display

Progress and elapsed time are measurements at the latest event. A stopped writer can leave a partial run on screen. The panel displays the last baseline of the most recently finished integration. A lower sideband runs from high sky frequency to low. With more than 2,049 points the panel shows the strongest sample per group and marks the group frequency approximate. Read the FX report for exact bins and all baselines. The displayed SNR is the broadband real-lag diagnostic. For a modulated spacecraft signal see the [packet and control comparison](DSLWP.md).
