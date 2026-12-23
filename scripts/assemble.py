"""Assemble the single-file page: inline CSS, D3 from npm, rotation engine, app and all data."""
import sys, os, json
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "dist", "index.html")
rd = lambda p: open(os.path.join(root, p), encoding="utf-8").read()
html = rd("src/index.html")
d3 = rd("node_modules/d3-array/dist/d3-array.min.js") + "\n" + rd("node_modules/d3-geo/dist/d3-geo.min.js")
def data_tag(id_, path, keep=None):
    obj = json.load(open(os.path.join(root, path), encoding="utf-8"))
    if keep:
        obj = {k: obj[k] for k in keep}
    txt = json.dumps(obj, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    return f'<script type="application/json" id="{id_}">{txt}</script>'
tags = "\n".join([
    data_tag("d-rot", "build/rotations.json", ["seq"]),
    data_tag("d-topo", "build/topologies.json"),
    data_tag("d-static", "build/static.json"),
    data_tag("d-volc", "build/volcanics.json"),
    data_tag("d-llsvp", "build/llsvp.json"),
    data_tag("d-ts", "build/timescale.json"),
    data_tag("d-age", "build/agegrid.json"),
])
for k, v in (("/*__CSS__*/", rd("src/style.css")), ("/*__D3__*/", d3), ("/*__ROT__*/", rd("src/rotation.js")),
             ("<!--__DATA__-->", tags), ("/*__APP__*/", rd("src/app.js"))):
    assert html.count(k) == 1, k
    html = html.replace(k, v if k == "<!--__DATA__-->" else v.replace("</script", "<\\/script"))
os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
open(out, "w", encoding="utf-8").write(html)
print(out, os.path.getsize(out), "bytes")
