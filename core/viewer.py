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