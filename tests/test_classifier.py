from anndata import AnnData
import numpy as np
from scipy.sparse import csr_matrix
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

import celltypist
from celltypist.models import Model


def test_annotate_sparse_h5ad_with_uncentered_scaling(tmp_path):
    genes = ["gene-a", "gene-b"]
    reference = np.array([[0.1, 0.4], [0.3, 0.4], [0.1, 0.9], [0.3, 0.9]])
    scaler = StandardScaler(with_mean=False).fit(reference)
    classifier = LogisticRegression().fit(scaler.transform(reference), ["a", "a", "b", "b"])
    classifier.features = np.array(genes)
    model = Model(classifier, scaler, {})

    expression = np.log1p([[10000.0, 0.0], [0.0, 10000.0]])
    dense = AnnData(expression)
    dense.var_names = genes
    sparse = AnnData(csr_matrix(expression))
    sparse.var_names = genes
    path = tmp_path / "sparse.h5ad"
    sparse.write_h5ad(path)

    expected = celltypist.annotate(dense, model=model)
    actual = celltypist.annotate(str(path), model=model)

    np.testing.assert_allclose(actual.decision_matrix, expected.decision_matrix)
    np.testing.assert_allclose(actual.probability_matrix, expected.probability_matrix)
    assert actual.predicted_labels.equals(expected.predicted_labels)
