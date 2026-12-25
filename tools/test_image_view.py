"""Exercise the bounded local input and the self-contained image viewer."""

import asyncio
import base64
import importlib.util
import sys
import json
import os
from pathlib import Path
import shutil
import stat
import struct
import subprocess
import tempfile
import unittest

import image_view


def sample():
    return {
        "schema": "doppio.image.v1",
        "source": "Synthetic",
        "epoch": "2020-05-03T08:30:00",
        "npix": 8,
        "cell_mas": 0.05,
        "visibilities": 120,
        "antennas": 5,
        "scans": 12,
        "frequency_ghz": 8.4,
        "map": {"peak": 1.5, "rms": 0.1, "beam": [1.5, 0.9, 20.0], "algorithm": "dirty"},
        "relative_to": {"name": "<b>J1000+30", "ra": "10h00m00.0s", "dec": "30d00'00.0\"", "frame": "J2000"},
        "fit": {
            "ra": "10h00m00.1s",
            "dec": "32d00'00.0\"",
            "frame": "J2000",
            "east_mas": 0.5,
            "north_mas": -0.25,
            "fisher_mas": [0.01, 0.02],
            "bootstrap_mas": None,
            "flux": 1.0,
            "chi2_reduced": 1.1,
            "ambiguous": True,
        },
        "warnings": ["the position is ambiguous"],
        "planes": {"DIRTY": list(range(64)), "DIRTY BEAM": [1.0] * 64},
    }


class Viewer(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)
        self.path = Path(self.folder.name) / "selected.json"

    def write(self, data):
        self.path.write_text(json.dumps(data))

    def test_metadata_excludes_pixels_and_paths(self):
        self.write(sample())
        info, planes = image_view.load(self.path)
        self.assertNotIn("planes", info)
        self.assertNotIn(str(self.path), json.dumps(info))
        self.assertEqual(struct.unpack("<64f", base64.b64decode(planes["DIRTY"]))[32], 32)
        self.path.write_text("modified")
        self.assertEqual(info["source"], "Synthetic")

    def test_a_position_names_its_reference_or_says_there_is_none(self):
        self.write(sample())
        named = image_view.load(self.path)[0]["relative_to"]
        self.assertEqual(named, "calibrator <b>J1000+30, taken to be at 10h00m00.0s 30d00'00.0\" (J2000)")
        old = sample()
        del old["relative_to"]  # a snapshot from before the field
        for data in (old, {**sample(), "relative_to": None}):
            self.write(data)
            self.assertEqual(image_view.load(self.path)[0]["relative_to"], "reference not recorded")
        for wrong in ("J1000+30", {"name": "J1000+30"}, {**sample()["relative_to"], "name": 7}):
            with self.subTest(wrong=wrong), self.assertRaises((ValueError, TypeError, KeyError)):
                self.write({**sample(), "relative_to": wrong})
                image_view.load(self.path)

    def test_script_injection_and_overwrite(self):
        data = sample()
        data["source"] = "</script><script>alert(1)</script>"
        self.write(data)
        info, planes = image_view.load(self.path)
        out = self.path.with_suffix(".html")
        image_view.export(out, info, planes)
        text = out.read_text()
        self.assertNotIn(data["source"], text)
        self.assertIn("default-src 'none'", text)
        self.assertNotIn("const snapshot = null;", text)
        with self.assertRaises(FileExistsError):
            image_view.export(out, info, planes)

    @unittest.skipUnless(os.name == "posix", "requires Unix permissions")
    def test_html_is_private_even_in_a_shared_directory(self):
        self.write(sample())
        out = self.path.with_suffix(".html")
        previous = os.umask(0o022)
        try:
            image_view.export(out, *image_view.load(self.path))
        finally:
            os.umask(previous)
        self.assertEqual(stat.S_IMODE(out.stat().st_mode), 0o600)

    @unittest.skipUnless(shutil.which("node"), "optional Node.js for the MCP Apps bridge")
    def test_host_messages(self):
        self.write(sample())
        info, planes = image_view.load(self.path)
        subprocess.run(
            ["node", Path(__file__).with_suffix(".mjs")],
            input=json.dumps({"structuredContent": info, "_meta": {"planes": planes}}),
            text=True,
            check=True,
        )

    @unittest.skipUnless(importlib.util.find_spec("mcp"), "optional MCP SDK")
    def test_stdio(self):
        from mcp import ClientSession, StdioServerParameters
        from mcp.client.stdio import stdio_client

        self.write(sample())

        async def verify():
            server = StdioServerParameters(command=sys.executable, args=[image_view.__file__, str(self.path)])
            async with stdio_client(server) as (reader, writer):
                async with ClientSession(reader, writer) as session:
                    await session.initialize()
                    tools = (await session.list_tools()).tools
                    self.assertEqual([t.name for t in tools], ["inspect_image"])
                    tool = tools[0]
                    self.assertTrue(tool.annotations.readOnlyHint)
                    self.assertFalse(tool.inputSchema.get("properties"))
                    resource = (await session.list_resources()).resources[0]
                    self.assertEqual(str(resource.uri), tool.meta["ui"]["resourceUri"])
                    self.assertEqual(resource.mimeType, "text/html;profile=mcp-app")
                    app = await session.read_resource(resource.uri)
                    self.assertIn("ui/initialize", app.contents[0].text)
                    result = await session.call_tool(tool.name, {})
                    self.assertFalse(result.isError)
                    self.assertEqual(result.structuredContent["source"], "Synthetic")
                    self.assertIn("calibrator <b>J1000+30", result.content[0].text)
                    self.assertNotIn("planes", result.structuredContent)
                    self.assertEqual(set(result.meta["planes"]), {"DIRTY", "DIRTY BEAM"})

        asyncio.run(verify())

    def test_refuse_bad_maps(self):
        for field, value in [
            ("npix", 65536),
            ("schema", 9),
            ("cell_mas", float("nan")),
            ("planes", {"DIRTY": [1], "DIRTY BEAM": [1.0] * 64}),
            ("planes", {"DIRTY": [float("inf")] * 64, "DIRTY BEAM": [1.0] * 64}),
            ("planes", {"DIRTY": [True] * 64, "DIRTY BEAM": [1.0] * 64}),
            ("planes", {"OTHER": [0] * 64}),
        ]:
            with self.subTest(field=field), self.assertRaises(ValueError):
                self.write({**sample(), field: value})
                image_view.load(self.path)

    @unittest.skipUnless(hasattr(os, "O_NOFOLLOW"), "requires O_NOFOLLOW")
    def test_no_symlinks_or_fifos(self):
        self.write(sample())
        link = self.path.with_name("link")
        link.symlink_to(self.path)
        with self.assertRaises((OSError, ValueError)):
            image_view.load(link)
        fifo = self.path.with_name("pipe")
        os.mkfifo(fifo)
        with self.assertRaises(ValueError):
            image_view.load(fifo)


if __name__ == "__main__":
    unittest.main()
