"""The 3D structure view: protein, drug and the mutated residue in one picture.

Built as plain HTML with 3Dmol.js loaded from a pinned CDN build, then handed
to streamlit.components.v1.html. There is no Python 3Dmol dependency.

On residue numbering: the viewer selects on FILE numbers, not UniProt ones, so
service.structure_view() does the conversion. The mutation marker is placed at
an explicit XYZ coordinate rather than by residue number, so it is correct even
if 3Dmol's mmCIF parser numbers residues differently from Biopython.
"""

import html
import json

from ui import theme

# Pinned: an unpinned CDN build can change under the demo without warning.
CDN = "https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js"

# The box fills the whole iframe (100%, not a pixel height), so the page CSS
# can resize the iframe to fit its card and the viewer follows. The iframe's
# own height (set by the caller) is only the starting size.
TEMPLATE = """
<style>html, body { margin: 0; height: 100%; overflow: hidden; }</style>
<div style="position:relative;width:100%;height:100%;border-radius:10px;
            overflow:hidden;background:__INK__;">
  <div id="vp" style="width:100%;height:100%;position:relative;"></div>
  <button id="reset" style="position:absolute;top:10px;right:10px;z-index:10;
          padding:4px 11px;cursor:pointer;border-radius:7px;border:1px solid #ffffff33;
          background:#ffffff1a;color:#e8efed;font-size:12px;font-family:sans-serif;">
    Reset view</button>
</div>
<script src="__CDN__"></script>
<script>
(function () {
  const V = __VIEW__;
  const C = __COLORS__;

  const viewer = $3Dmol.createViewer("vp", {backgroundColor: C.ink});
  viewer.addModel(V.data, V.format);

  // Nothing is drawn unless it is given a style, so crystallisation extras
  // (water, buffer, ions) stay invisible without having to name them.
  viewer.setStyle({}, {});
  viewer.setStyle({chain: V.chain}, {cartoon: {color: C.protein, opacity: 0.92}});

  // the pocket lining, faint, so the drug is visibly sitting in something
  if (V.contacts && V.contacts.length) {
    viewer.addStyle({chain: V.chain, resi: V.contacts},
                    {stick: {color: C.protein, radius: 0.07, opacity: 0.55}});
  }

  // the drug
  viewer.addStyle({resn: V.ligand}, {stick: {color: C.drug, radius: 0.21}});

  // the residue the drug is covalently bonded to, if any
  if (V.covalent_resi !== null) {
    viewer.addStyle({chain: V.chain, resi: V.covalent_resi},
                    {stick: {color: C.drug, radius: 0.14}});
  }

  // the mutated residue: sticks by number, marker by coordinate
  if (V.mutation) {
    const m = V.mutation;
    viewer.addStyle({chain: V.chain, resi: m.file_resi},
                    {stick: {color: C.mutation, radius: 0.19}});
    const p = {x: m.coord[0], y: m.coord[1], z: m.coord[2]};
    viewer.addSphere({center: p, radius: 1.05, color: C.mutation, opacity: 0.9});
    viewer.addLabel(m.ref + m.uniprot_pos, {
      position: p, backgroundColor: C.ink, backgroundOpacity: 0.78,
      fontColor: "#ffffff", fontSize: 11, borderThickness: 0,
      inFront: true, alignment: "bottomCenter"});
  }

  function home() {
    // frame the pocket: the drug plus whatever sits within 10 A of it
    viewer.zoomTo({within: {distance: 10, sel: {resn: V.ligand}}});
    viewer.zoom(0.85);
    viewer.render();
  }
  document.getElementById("reset").onclick = home;
  home();
})();
</script>
"""


def structure_html(view):
    """HTML for one structure view, from service.structure_view()."""
    colors = {"ink": theme.INK, "protein": theme.PROTEIN,
              "drug": theme.DRUG, "mutation": theme.MUTATION}
    return (TEMPLATE
            .replace("__VIEW__", json.dumps(view))
            .replace("__COLORS__", json.dumps(colors))
            .replace("__INK__", theme.INK)
            .replace("__CDN__", CDN))


def placeholder_html(text="Pick a mutation and rank candidates to see the structure"):
    return (f'<style>html, body {{ margin: 0; height: 100%; }}</style>'
            f'<div style="height:100%;border-radius:10px;background:{theme.INK};'
            f'color:#8a9a96;display:flex;align-items:center;justify-content:center;'
            f'font-family:sans-serif;font-size:0.88rem;text-align:center;padding:0 1rem;'
            f'box-sizing:border-box">{html.escape(text)}</div>')


def legend_html():
    """The colour key under the viewer, as the mockup draws it."""
    def dot(color, label):
        return (f'<span style="display:inline-flex;align-items:center;gap:0.35rem;">'
                f'<span style="width:9px;height:9px;border-radius:2px;'
                f'background:{color};display:inline-block"></span>'
                f'<span style="color:{color};font-weight:600">{label}</span></span>')
    return (f'<div style="display:flex;gap:1.1rem;flex-wrap:wrap;align-items:center;'
            f'font-size:0.79rem;margin-top:0.45rem">'
            + dot(theme.PROTEIN, "Protein") + dot(theme.DRUG, "Drug")
            + dot(theme.MUTATION, "Mutation")
            + f'<span style="color:{theme.MUTED}">Protein and drug in one view '
              f'&middot; drag to rotate, scroll to zoom</span></div>')
