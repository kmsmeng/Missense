import py3Dmol

def structure_html(pdb_path, pos, width=650, height=450):
    with open(pdb_path) as f:
        pdb_text = f.read()

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_text, "pdb")
    # color by pLDDT (stored in the B-factor column): low = red, high = blue
    view.setStyle({"cartoon": {"colorscheme": {
        "prop": "b", "gradient": "roygb", "min": 50, "max": 90}}})
    # highlight the mutated residue
    view.addStyle({"resi": pos}, {"stick": {"color": "magenta", "radius": 0.35}})
    view.addStyle({"resi": pos}, {"sphere": {"color": "magenta", "scale": 0.5}})
    view.zoomTo({"resi": pos})
    view.zoom(0.2)
    # view.zoomTo()
    return view._make_html()



# import py3Dmol
# import json

# def structure_html(pdb_path, pos, width=650, height=450):
#     with open(pdb_path) as f:
#         pdb_text = f.read()

#     # Extract chain sequences from PDB ATOM records
#     aa_map = {
#         "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D",
#         "CYS": "C", "GLU": "E", "GLN": "Q", "GLY": "G",
#         "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
#         "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
#         "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"
#     }

#     chains = {}

#     for line in pdb_text.splitlines():
#         if not line.startswith("ATOM"):
#             continue

#         chain = line[21].strip() or " "
#         resi = line[22:26].strip()
#         resn = line[17:20].strip()

#         if chain not in chains:
#             chains[chain] = {}

#         if resi not in chains[chain] and resn in aa_map:
#             chains[chain][resi] = aa_map[resn]

#     chain_info = {
#         chain: {
#             "sequence": "".join(residues.values()),
#             "residues": len(residues)
#         }
#         for chain, residues in chains.items()
#     }

#     view = py3Dmol.view(width=width, height=height)
#     view.addModel(pdb_text, "pdb")

#     # Initial coloring by pLDDT
#     view.setStyle({
#         "cartoon": {
#             "colorscheme": {
#                 "prop": "b",
#                 "gradient": "roygb",
#                 "min": 50,
#                 "max": 90
#             }
#         }
#     })

#     # Highlight mutated residue
#     view.addStyle(
#         {"resi": pos},
#         {"stick": {"color": "magenta", "radius": 0.35}}
#     )
#     view.addStyle(
#         {"resi": pos},
#         {"sphere": {"color": "magenta", "scale": 0.5}}
#     )

#     view.zoomTo({"resi": pos})
#     view.zoom(0.2)

#     html = view._make_html()

#     # Interactive chain selection
#     interaction_js = f"""
#     <div id="chain-info"
#          style="font-family:Arial; padding:10px;
#                 background:#f4f4f4; margin-top:8px;">
#         <b>Selected chain:</b> None
#         <div id="chain-details">Click a protein chain to inspect it.</div>
#     </div>

#     <script>
#     const chainInfo = {json.dumps(chain_info)};

#     // Wait for viewer initialization
#     setTimeout(function() {{

#         let viewer = null;

#         // Find the 3Dmol viewer instance
#         for (const key in window) {{
#             try {{
#                 if (window[key] &&
#                     typeof window[key].setStyle === "function" &&
#                     typeof window[key].getModel === "function") {{
#                     viewer = window[key];
#                     break;
#                 }}
#             }} catch(e) {{}}
#         }}

#         if (!viewer) return;

#         let selectedChain = null;

#         viewer.setClickable(
#             {{atom: true}},
#             true,
#             function(atom, viewer, event, container) {{

#                 const chain = atom.chain;

#                 if (!chainInfo[chain]) return;

#                 selectedChain = chain;

#                 // Restore original pLDDT coloring
#                 viewer.setStyle(
#                     {{}},
#                     {{
#                         cartoon: {{
#                             colorscheme: {{
#                                 prop: "b",
#                                 gradient: "roygb",
#                                 min: 50,
#                                 max: 90
#                             }}
#                         }}
#                     }}
#                 );

#                 // Highlight selected chain
#                 viewer.setStyle(
#                     {{chain: chain}},
#                     {{
#                         cartoon: {{color: "cyan"}}
#                     }}
#                 );

#                 // Preserve mutation highlight
#                 viewer.addStyle(
#                     {{resi: {int(pos)}, chain: chain}},
#                     {{
#                         stick: {{color: "magenta", radius: 0.35}},
#                         sphere: {{color: "magenta", scale: 0.5}}
#                     }}
#                 );

#                 viewer.render();

#                 const info = chainInfo[chain];

#                 document.getElementById("chain-info").innerHTML =
#                     "<b>Selected chain: " + chain + "</b>" +
#                     "<p>Residues: " + info.residues + "</p>" +
#                     "<p><b>Amino acid sequence:</b></p>" +
#                     "<textarea readonly style='width:100%;height:100px'>" +
#                     info.sequence +
#                     "</textarea>";
#             }}
#         );

#     }}, 1000);
#     </script>
#     """

#     return html.replace("</body>", interaction_js + "</body>")
