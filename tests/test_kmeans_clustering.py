import numpy as np
import pandas as pd

from lig3dlens.kmeans_clustering import find_cluster_centers_opt, kmeans_cluster


def _groups_df():
    # three well-separated groups of 24-bit fingerprints, listed group by group
    rng = np.random.default_rng(0)
    rows, names = [], []
    for g in range(3):
        for i in range(6):
            fp = np.zeros(24, dtype=np.int8)
            fp[g * 8 : (g + 1) * 8] = 1
            fp[g * 8 + rng.integers(8)] = 0  # a little noise inside the group
            rows.append(fp)
            names.append(f"CMPD-{g}-{i}")
    return pd.DataFrame({"smiles": ["C"] * len(rows), "Mol_ID": names, "fp": rows})


def test_one_center_per_cluster_closest_to_its_centre():
    df = _groups_df()
    fps = np.array(df.fp.tolist(), dtype=float)
    df["Cluster"] = np.repeat([0, 1, 2], 6)
    centers = np.array([fps[df.Cluster == k].mean(axis=0) for k in range(3)])
    centers[1] = fps[9]  # make one member sit exactly on its cluster's centre

    flags = find_cluster_centers_opt(df, centers)

    picked = np.flatnonzero(flags == "Yes")
    assert sorted(df.Cluster[picked]) == [0, 1, 2]
    assert 9 in picked
    for i in picked:
        k = df.Cluster[i]
        members = np.flatnonzero(df.Cluster == k)
        d = np.linalg.norm(fps[members] - centers[k], axis=1)
        assert np.isclose(np.linalg.norm(fps[i] - centers[k]), d.min())


def test_kmeans_cluster_marks_a_representative_of_every_cluster():
    df = kmeans_cluster(_groups_df(), 3)

    assert df.Cluster.nunique() == 3
    picked = df[df.Center == "Yes"]
    assert len(picked) == 3
    assert picked.Cluster.nunique() == 3
