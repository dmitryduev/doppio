// Run the actual UI script with a local, in-memory MCP host and a minimal canvas.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { runInNewContext } from "node:vm";

const html = readFileSync(new URL("image_view.html", import.meta.url), "utf8");
const result = JSON.parse(readFileSync(0, "utf8"));
const sent = [];
const parent = { postMessage: msg => sent.push(msg) };
let receive;
const window = {
    parent,
    addEventListener: (_, cb) => { receive = cb; },
    removeEventListener: () => { receive = undefined; },
};
const deliver = (message, source = parent) => receive({source, data: {jsonrpc: "2.0", ...message}});
const context = new Proxy({
    createImageData: (w, h) => ({data: new Uint8ClampedArray(w * h * 4)}),
}, {get: (target, key) => target[key] ?? (() => {})});
const element = () => ({
    children: [], value: 500, width: 800, height: 800, hidden: true,
    append(...items) { this.children.push(...items); },
    replaceChildren() { this.children = []; },
    getContext: () => context,
    setAttribute() {},
});
const nodes = new Map();
const get = id => {
    if (!nodes.has(id)) nodes.set(id, element());
    return nodes.get(id);
};
const document = {body: {offsetWidth: 600, offsetHeight: 480}, getElementById: get, createElement: element};
class ResizeObserver {
    constructor(cb) { this.observe = cb; }
    disconnect() {}
}
runInNewContext(html.split("<script>")[1].split("</script>")[0], {
    document, window, parent, ResizeObserver, atob: s => Buffer.from(s, "base64").toString("latin1"),
});
const [init] = sent;
assert.equal(init.method, "ui/initialize");
assert.equal(init.params.appCapabilities.availableDisplayModes.join(), "inline");
deliver({id: init.id, result: {protocolVersion: init.params.protocolVersion}});
assert.equal(sent[1].method, "ui/notifications/initialized");
assert.equal(sent[2].method, "ui/notifications/size-changed");
assert.equal(sent[2].params.height, 480);
assert.equal(sent[2].params.width, 600);
deliver({method: "ping", id: "health"});
assert.equal(sent.at(-1).id, "health");

const show = {method: "ui/notifications/tool-result", params: result};
deliver(show, {}); // another iframe
assert.equal(get("ready").hidden, true);
const badPixels = Buffer.from(result._meta.planes.DIRTY, "base64");
badPixels.writeFloatLE(NaN);
const invalid = {...result._meta.planes, DIRTY: badPixels.toString("base64")};
for (const problem of [
    {...show, params: {...result, isError: true}},
    {...show, params: {...result, _meta: {planes: {}}}},
    {...show, params: {...result, _meta: {planes: invalid}}},
    {method: "ui/notifications/tool-input", params: {arguments: {}}},
    {method: "ui/notifications/tool-cancelled"},
]) {
    deliver(show);
    assert.equal(get("ready").hidden, false);
    const shown = get("fit").children.map(cell => cell.textContent);
    assert.equal(shown[shown.indexOf("Relative to") + 1], result.structuredContent.relative_to);
    assert.ok(shown.includes("Ambiguous position"));
    assert.equal(get("warnings").children[0].textContent, result.structuredContent.warnings[0]);
    assert.match(get("probe").textContent, /\+36\.000000 Jy\/beam/);
    deliver(problem);
    assert.equal(get("ready").hidden, true);
    assert.notEqual(get("source").textContent, result.structuredContent.source);
}
assert.equal(get("message").textContent, "Image request canceled.");
const {relative_to: _, ...unnamed} = result.structuredContent;
deliver({...show, params: {...result, structuredContent: unnamed}});
assert.ok(get("fit").children.some(cell => cell.textContent === "reference not recorded"));
deliver({id: 2, method: "ui/resource-teardown"});
assert.equal(sent.at(-1).id, 2);
assert.equal(receive, undefined);
assert.ok(!JSON.stringify(sent).includes(result.structuredContent.source));
