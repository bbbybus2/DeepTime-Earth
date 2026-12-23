"""Parse the ICS International Chronostratigraphic Chart (RDF/Turtle, i-c-stratigraphy/chart)
into a compact JSON list of time units (eon, era, period, epoch) with ages and official colours.

Chinese labels in the chart are chronostratigraphic (系/界/宇/统); they are converted to the
geochronologic forms used for time (纪/代/宙/世).
"""
import re, json, re, sys

src, out = sys.argv[1], sys.argv[2]
txt = open(src, encoding="utf-8").read()

blocks = re.split(r"\n(?=gtsd:[A-Za-z0-9_-]+\n    a skos:Concept)", txt)
units = []
for b in blocks:
    m = re.match(r"gtsd:([A-Za-z0-9_-]+)\n    a skos:Concept", b)
    if not m:
        continue
    uid = m.group(1)
    rank = re.search(r"gts:rank rank:(\w+)", b)
    if not rank:
        continue
    rank = rank.group(1)
    if rank not in ("Super-Eon", "Eon", "Era", "Period", "Sub-Period", "Epoch", "Age"):
        continue
    def label(lang):
        i = b.find("skos:prefLabel")
        if i < 0:
            return None
        j = b.find('" ;', i)          # the property ends at the first label followed by ';'
        k = b.find("\n", j)
        sect = b[i:k if k > 0 else len(b)]
        for v, l in re.findall(r'"([^"\n]*)"@([\w-]+)', sect):
            if l == lang:
                return v
        return None
    en, zh = label("en"), label("zh")
    bb = re.search(r"time:hasBeginning\s*\[(.*?)\]", b, re.S)
    ee = re.search(r"time:hasEnd\s*\[(.*?)\]", b, re.S)
    beg = end = None
    if bb:
        v = re.search(r"gtsd:inMYA\s+([0-9.]+)", bb.group(1)); er = re.search(r"schema:marginOfError\s+([0-9.]+)", bb.group(1))
        beg = (float(v.group(1)), float(er.group(1)) if er else None, "uncertain" in bb.group(1)) if v else None
    if ee:
        v = re.search(r"gtsd:inMYA\s+([0-9.]+)", ee.group(1))
        end = float(v.group(1)) if v else None
    col = re.search(r'schema:color "(#[0-9A-Fa-f]{6})"', b)
    broader = re.search(r"skos:broader gtsd:([A-Za-z0-9_-]+)", b)
    if beg is None or end is None:
        continue
    units.append(dict(id=uid, rank=rank, en=en, zh=zh, b=beg[0], err=beg[1], approx=beg[2], e=end,
                      c=col.group(1).upper() if col else None,
                      parent=broader.group(1) if broader else None))

suffix = {"系": "纪", "界": "代", "宇": "宙", "统": "世", "阶": "期"}
for u in units:
    if u["zh"]:
        z = re.sub(r"\s+", "", u["zh"])
        if z and z[-1] in suffix:
            z = z[:-1] + suffix[z[-1]]
        u["zh"] = z

# Lower/Middle/Upper series carry no labels of their own in the RDF: derive the geochronologic names
# (Lower -> Early, Upper -> Late; Chinese 早/中/晚 ... 世) from the parent unit.
PARENT_ZH = {"Ordovician": "奥陶", "Devonian": "泥盆", "Mississippian": "密西西比", "Pennsylvanian": "宾夕法尼亚",
             "Triassic": "三叠", "Jurassic": "侏罗", "Cretaceous": "白垩"}
for u in units:
    m = re.match(r"^(Lower|Middle|Upper)(Ordovician|Devonian|Mississippian|Pennsylvanian|Triassic|Jurassic|Cretaceous)$", u["id"])
    if m:
        pos, par = m.groups()
        u["en"] = {"Lower": "Early", "Middle": "Middle", "Upper": "Late"}[pos] + " " + par
        u["zh"] = {"Lower": "早", "Middle": "中", "Upper": "晚"}[pos] + PARENT_ZH[par] + "世"
keep = [u for u in units if u["rank"] in ("Eon", "Era", "Period", "Epoch") and u["e"] < 1800.0001]
keep.sort(key=lambda u: (["Eon", "Era", "Period", "Epoch"].index(u["rank"]), -u["b"]))
json.dump(keep, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=0)
for u in keep:
    if u["rank"] != "Epoch":
        print(f'{u["rank"]:7s} {u["id"]:18s} {u["zh"] or "":8s} {u["b"]:8.3f}-{u["e"]:8.3f} ±{u["err"]} {u["c"]}')
print(len(keep), "units")
