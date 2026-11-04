# import py3Dmol

# def structure_html(pdb_path, pos, width=650, height=450):
#     with open(pdb_path) as f:
#         pdb_text = f.read()

#     view = py3Dmol.view(width=width, height=height)
#     view.addModel(pdb_text, "pdb")
#     # color by pLDDT (stored in the B-factor column): low = red, high = blue
#     view.setStyle({"cartoon": {"colorscheme": {
#         "prop": "b", "gradient": "roygb", "min": 50, "max": 90}}})
#     # highlight the mutated residue
#     view.addStyle({"resi": pos}, {"stick": {"color": "magenta", "radius": 0.35}})
#     view.addStyle({"resi": pos}, {"sphere": {"color": "magenta", "scale": 0.5}})
#     view.zoomTo({"resi": pos})
#     view.zoom(0.2)
#     # view.zoomTo()
#     return view._make_html()



import json

TEMPLATE = """
<div style="position:relative;width:100%;height:__HEIGHT__px;">
  <div id="viewer" style="width:100%;height:100%;"></div>
  <button id="replay" style="position:absolute;top:8px;right:8px;z-index:10;
          padding:4px 10px;cursor:pointer;">Replay</button>
</div>
<script src="https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js"></script>
<script>
const pdb = __PDB__;
const pos = __POS__;
const viewer = $3Dmol.createViewer("viewer", {backgroundColor: "white"});
viewer.addModel(pdb, "pdb");
viewer.setStyle({}, {cartoon: {colorscheme: {prop: "b", gradient: "roygb", min: 50, max: 90}}});
viewer.addStyle({resi: pos}, {stick: {color: "magenta", radius: 0.35}});
viewer.addStyle({resi: pos}, {sphere: {color: "magenta", scale: 1.0}});

let timer = null;
function intro() {
  clearTimeout(timer);
  viewer.spin(false);
  viewer.zoomTo();                       // whole protein
  viewer.render();
  viewer.spin("y", 1);                   // slow spin
  timer = setTimeout(function () {
    viewer.spin(false);
    // glide in to the residue and its neighbours within 10 angstroms
    viewer.zoomTo({within: {distance: 10, sel: {resi: pos}}}, 1500);
  }, __SPIN_MS__);
}
document.getElementById("replay").onclick = intro;
intro();
</script>
"""


def structure_html(pdb_path, pos, height=450, spin_seconds=4):
    with open(pdb_path) as f:
        pdb = f.read()
    return (TEMPLATE
            .replace("__PDB__", json.dumps(pdb))
            .replace("__POS__", str(int(pos)))
            .replace("__HEIGHT__", str(height))
            .replace("__SPIN_MS__", str(int(spin_seconds * 1000))))

def placeholder_html(height=450):
    return f"""
<div style="height:{height}px;display:flex;align-items:center;justify-content:center;
            background:#f3f4f6;color:#6b7280;font-family:sans-serif;border-radius:8px;">
  Enter a variant to load its 3D structure here
</div>"""
