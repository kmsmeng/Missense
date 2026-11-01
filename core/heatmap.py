import pandas as pd
import plotly.graph_objects as go

# rows grouped by chemical type, as in the reference image
AA_ORDER = list("GAVLISTCMDNEQRKHFYWP")


def load_matrix(acc):
    """Read the cached AlphaMissense file into an amino-acid x position table."""
    df = pd.read_csv(f"data/cache/AM-{acc}.csv")
    df["ref"] = df["protein_variant"].str[0]
    df["pos"] = df["protein_variant"].str[1:-1].astype(int)
    df["alt"] = df["protein_variant"].str[-1]
    matrix = df.pivot(index="alt", columns="pos", values="am_pathogenicity")
    matrix = matrix.reindex(AA_ORDER)
    ref_seq = df.drop_duplicates("pos").set_index("pos")["ref"].sort_index()
    return matrix, ref_seq


def make_heatmap(matrix, ref_seq, pos, alt, window=20):
    positions = list(matrix.columns)
    rows = list(matrix.index)
    hover = [[f"{ref_seq[p]}{p}{a}" for p in positions] for a in rows]

    fig = go.Figure(go.Heatmap(
        z=matrix.values, x=positions, y=rows, customdata=hover,
        colorscale="RdBu_r", zmin=0, zmax=1, xgap=1, ygap=1,
        hovertemplate="%{customdata}: %{z:.3f}<extra></extra>",
        hoverongaps=False,
        colorbar=dict(title="Pathogenicity"),
    ))

    # outline the chosen variant's cell, and its whole column more lightly
    i = rows.index(alt)
    fig.add_shape(type="rect", x0=pos - 0.5, x1=pos + 0.5, y0=-0.5, y1=len(rows) - 0.5,
                  line=dict(color="black", width=1))
    fig.add_shape(type="rect", x0=pos - 0.5, x1=pos + 0.5, y0=i - 0.5, y1=i + 0.5,
                  line=dict(color="black", width=3))

    last = positions[-1]
    fig.update_xaxes(title="Residue position",
                     range=[max(0.5, pos - window - 0.5), min(last + 0.5, pos + window + 0.5)],
                     rangeslider=dict(visible=True))
    fig.update_yaxes(title="New amino acid", autorange="reversed")
    fig.update_layout(plot_bgcolor="black", height=520, margin=dict(t=30, b=30))
    return fig