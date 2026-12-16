# -*- coding: utf-8 -*-
"""cerberus_visual.py: Module for creating the plotly figures
"""

import re
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import plotly.express as px
import plotly.graph_objects as go
import hydraMPP

# global vars
SUN_LIMIT = 15


########## Create Sunburst Figures ##########
def graphSunburst(tables):
    figs = {}
    for dbName,table in tables.items():
        if not Path(table).exists():
            continue
        df: pd.DataFrame = pd.read_csv(table, sep='\t')

        # Filter top MAX_DEPTH
        try:
            levels = int(max(df[df.Level != 'Function'].Level))
            dfLevels = []
            for i in range(1,levels+1):
                filter = df['Level']==str(i)
                dfLevels.append( df[filter].sort_values(by='Count', ascending=False, inplace=False).head(SUN_LIMIT) )
            filter = df['Level']=='Function'
            dfLevels.append( df[df['Level']=='Function'].sort_values(by='Count', ascending=False, inplace=False).head(SUN_LIMIT) )
            df = pd.concat(dfLevels)
        except:
            continue

        # Add the Database Type for parent
        df['Type'] = dbName

        # Create Sunburst Figure
        sun = px.sunburst(
            df, path = ['Type','Level','Name'],
            values = 'Count',
            color = 'Count',
            color_continuous_scale = 'RdBu'
        )
        sun.update_traces(textfont=dict(family=['Arial Black', 'Arial'],size=[15]))
        figs[dbName] = sun

    return figs


######### Create PCA Graph ##########
@hydraMPP.remote
def graphPCA(dfTables:dict):

    # Run PCA and add to Plots
    figs = {}
    for name,file in dfTables.items():
        df = pd.read_csv(file, sep='\t').set_index('ID', drop=True).T
        if df.empty:
            continue
        df = df.fillna(0).astype(int)
        figs[name] = {}

        # Do PCA
        X = df.copy()

        X.sort_index(inplace=True)

        scaler = StandardScaler()
        scaler.fit(X)
        X_scaled = scaler.transform(X)

        pca = PCA()
        X_pca = pca.fit_transform(X_scaled)

        # Loadings table
        loadings = pd.DataFrame(
            pca.components_.T,
            columns=[f"PC{pc}" for pc in range(1, pca.n_components_+1)], index=df.columns)
        loadings.reset_index(inplace=True) # Move index to column and re-index
        dfLoadings = pd.DataFrame()
        
        # Loading Matrix
        loadings_matrix = pd.DataFrame(
            pca.components_.T * np.sqrt(pca.explained_variance_),
            columns=[f"PC{pc}" for pc in range(1, pca.n_components_+1)], index=df.columns)
        loadings_matrix.reset_index(inplace=True) # Move index to column and re-index
        dfLoadings_matrix = pd.DataFrame()

        # Create Scree Plot
        figScree = px.bar(
            x=range(1, pca.n_components_+1),
            y=np.round(pca.explained_variance_ratio_*100, decimals=2),
            labels={'x':'Principal Component', 'y':'Percent Variance Explained'},
            title="Scree Plot"
        )
        figScree.update_xaxes(dtick=1)
        
        # Create 3D Plot
        labels = {str(i): f"PC {str(i+1)} ({var:.2f}%)"
            for i,var in enumerate(pca.explained_variance_ratio_ * 100)}

        if len(labels) > 2:
            fig3d = px.scatter_3d(
                X_pca, x=0, y=1, z=2, color=X.index,
                labels=labels)
            fig3d.update_layout(scene = dict(
                    xaxis = dict(
                        backgroundcolor="White",
                        gridcolor="LightGray",
                        showbackground=False,
                        zerolinecolor="LightGray"
                        ),
                    yaxis = dict(
                        backgroundcolor="White",
                        gridcolor="LightGray",
                        showbackground=False,
                        zerolinecolor="LightGray"
                        ),
                    zaxis = dict(
                        backgroundcolor="White",
                        gridcolor="LightGray",
                        showbackground=False,
                        zerolinecolor="LightGray"
                        ),
                  ))
        else:
            print("WARNING: Insufficient data in", name, "results for 3D PCA Plot")
            fig3d = None


        # Add Figures to Dictionary
        # (Key is displayed in the HTML Report and file names)
        if fig3d:
            figs[name]["PCA"] = fig3d
            figs[name]["Scree_Plot"] = figScree
        figs[name]["Loadings"] = dfLoadings
        figs[name]["Loading_Matrix"] = loadings_matrix
#        figs[name]["Counts_Table"] = df.T.reset_index().rename(columns={'index':'KO'})
        continue

    return figs


########## Create Barchart Data ##########
# The bar chart page draws one chart and drills down through the levels on click
# (cerberus_report.write_barchart_html), so only the tree of counts is built here.

def build_bar_tree(rollup_tsv, name:str) -> dict:
    """Tree of counts from a rollup table (columns L1..Ln, ID, Function, Count).

    Each row adds its Count to every node on its path: its levels, then
    '<ID>: <Function>' as the leaf. An empty level with a filled one below it becomes
    '(no L<n>)', so every step down the tree is one level; trailing empty levels are
    skipped. Nodes are {"n": name, "c": count, "k": [children]}, children sorted by
    count (largest first); leaves have no "k".
    """
    df = pd.read_csv(rollup_tsv, sep='\t', dtype=str, keep_default_na=False)
    level_cols = [col for col in df.columns if re.fullmatch(r"L\d+", col)]
    root = {"n": name, "c": 0, "k": {}}
    for row in df.to_dict('records'):
        count = int(float(row['Count'] or 0))
        levels = [row[col] for col in level_cols]
        while levels and not levels[-1]:
            levels.pop()
        path = [label or f"(no {col})" for label,col in zip(levels, level_cols)]
        path.append(f"{row['ID']}: {row['Function']}" if row.get('Function') else row['ID'])
        node = root
        node["c"] += count
        for label in path:
            node = node["k"].setdefault(label, {"n": label, "c": 0, "k": {}})
            node["c"] += count

    def finish(node):
        children = sorted(node.pop("k").values(), key=lambda child: child["c"], reverse=True)
        if children:
            node["k"] = [finish(child) for child in children]
        return node
    return finish(root)


def graphSunburstTree(trees:dict, maxdepth:int=3) -> dict:
    """Sunburst figures from bar chart trees ({database: tree}, see build_bar_tree()).

    Unlike graphSunburst(), which shows the top SUN_LIMIT names of each level side by
    side, this keeps the hierarchy: every node is a slice inside its parent, sized by
    its count (a node's count is the sum of its children's). maxdepth rings are shown
    at a time; clicking a slice zooms into it.
    """
    figs = dict()
    for dbName,tree in trees.items():
        if not tree.get("c"):
            continue
        ids, labels, parents, values = [], [], [], []
        def add(node, parent):
            ids.append(f"n{len(ids)}") # names repeat in different branches, so ids are numbered
            labels.append(node["n"])
            parents.append(parent)
            values.append(node["c"])
            this = ids[-1]
            for child in node.get("k", []):
                add(child, this)
        add(tree, "")
        fig = go.Figure(go.Sunburst(
            ids=ids, labels=labels, parents=parents, values=values,
            branchvalues="total", maxdepth=maxdepth, sort=False,
            insidetextorientation="radial",
            hovertemplate="<b>%{label}</b><br>Count: %{value}<br>%{percentParent:.1%} of %{parent}<br>%{percentRoot:.1%} of all<extra></extra>",
        ))
        fig.update_layout(margin=dict(t=10, l=10, r=10, b=10), height=800)
        figs[dbName] = fig
    return figs


@hydraMPP.remote
def graphBarcharts(rollup_files:dict):
    """Bar chart trees for one sample: {database: tree}, see build_bar_tree()."""
    trees = dict()
    for dbName,filepath in rollup_files.items():
        try:
            trees[dbName] = build_bar_tree(filepath, dbName)
        except Exception as e:
            print(f"WARNING: could not create bar charts for {dbName}: {e}")
    return trees
