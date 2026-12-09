from . import classifier
from .models import Model, HierModel
from typing import Optional, Union
import numpy as np
import pandas as pd
from anndata import AnnData
from . import logger

def _return_over_clustering(pre_result, over_clustering, use_GPU):
    """Return usable over_clustering. This function is for internal use."""
    if over_clustering is None:
        over_clustering = classifier.over_cluster(pre_result.adata, use_GPU = use_GPU)
    elif isinstance(over_clustering, str):
        if over_clustering in pre_result.adata.obs:
            over_clustering = pre_result.adata.obs[over_clustering]
        else:
            logger.info(f"👀 Did not identify '{over_clustering}' as a cell metadata column, assume it to be a plain text file")
            try:
                with open(over_clustering, 'rt') as f:
                    over_clustering = [x.strip() for x in f]
            except Exception as e:
                raise Exception(
                        f"🛑 {e}")
    return over_clustering

def annotate(filename: Union[AnnData, str] = "",
             model: Optional[Union[str, Model]] = None,
             transpose_input: bool = False,
             gene_file: Optional[str] = None,
             cell_file: Optional[str] = None,
             mode: str = 'best match',
             p_thres: float = 0.5,
             majority_voting: bool = False,
             over_clustering: Optional[Union[str, list, tuple, np.ndarray, pd.Series, pd.Index]] = None,
             use_GPU: bool = False,
             min_prop: float = 0.0) -> classifier.AnnotationResult:
    """
    Run flat celltyping and (optional) majority voting to annotate the input dataset.

    Parameters
    ----------
    filename
        Path to the input count matrix (supported types are csv, txt, tsv, tab and mtx) or AnnData (h5ad).
        If it's the former, a cell-by-gene format is desirable (see `transpose_input` for more information).
        Also accepts the input as an :class:`~anndata.AnnData` object already loaded in memory.
        Genes should be gene symbols in order to use the default model. Non-expressed genes are preferred to be provided as well.
    model
        Flat model used to predict the input cells. Default to using the `'Immune_All_Low.pkl'` model if not provided.
        Can be a :class:`~celltypist.models.Model` object that wraps the logistic Classifier and the StandardScaler, the
        path to the desired model file, or the model name.
        To see all available models and their descriptions, use :func:`~celltypist.models.models_description`.
    transpose_input
        Whether to transpose the input matrix. Set to `True` if `filename` is provided in a gene-by-cell format.
        (Default: `False`)
    gene_file
        Path to the file which stores each gene per line corresponding to the genes used in the provided mtx file.
        Ignored if `filename` is not provided in the mtx format.
    cell_file
        Path to the file which stores each cell per line corresponding to the cells used in the provided mtx file.
        Ignored if `filename` is not provided in the mtx format.
    mode
        The way cell prediction is performed.
        For each query cell, the default (`'best match'`) is to choose the cell type with the largest score/probability as the final prediction.
        Setting to `'prob match'` will enable a multi-label classification, which assigns 0 (i.e., unassigned), 1, or >=2 cell type labels to each query cell.
        (Default: `'best match'`)
    p_thres
        Probability threshold for the multi-label classification. Ignored if `mode` is `'best match'`.
        (Default: 0.5)
    majority_voting
        Whether to refine the predicted labels by running the majority voting classifier after over-clustering.
        (Default: `False`)
    over_clustering
        This argument can be provided in several ways:
        1) an input plain file with the over-clustering result of one cell per line.
        2) a string key specifying an existing metadata column in the AnnData (pre-created by the user).
        3) a python list, tuple, numpy array, pandas series or index representing the over-clustering result of the input cells.
        4) if none of the above is provided, will use a heuristic over-clustering approach according to the size of input data.
        Ignored if `majority_voting` is set to `False`.
    use_GPU
        Whether to use GPU for over clustering on the basis of `rapids-singlecell`. This argument is only relevant when `majority_voting = True`.
        (Default: `False`)
    min_prop
        For the dominant cell type within a subcluster, the minimum proportion of cells required to support naming of the subcluster by this cell type.
        Ignored if `majority_voting` is set to `False`.
        Subcluster that fails to pass this proportion threshold will be assigned `'Heterogeneous'`.
        (Default: 0.0)

    Returns
    ----------
    :class:`~celltypist.classifier.AnnotationResult`
        An :class:`~celltypist.classifier.AnnotationResult` object. Four important attributes within this class are:
        1) :attr:`~celltypist.classifier.AnnotationResult.predicted_labels`, predicted labels from celltypist.
        2) :attr:`~celltypist.classifier.AnnotationResult.decision_matrix`, decision matrix from celltypist.
        3) :attr:`~celltypist.classifier.AnnotationResult.probability_matrix`, probability matrix from celltypist.
        4) :attr:`~celltypist.classifier.AnnotationResult.adata`, AnnData representation of the input data.
    """
    #load model
    if isinstance(model, HierModel):
        raise TypeError(
                f"🛑 A hierarchical model is provided, whereas `celltypist.annotate` only supports flat model annotation")
    lr_classifier = model if isinstance(model, Model) else Model.load(model)
    #construct Classifier class
    clf = classifier.Classifier(filename = filename, model = lr_classifier, transpose = transpose_input, gene_file = gene_file, cell_file = cell_file)
    #predict
    predictions = clf.celltype(mode = mode, p_thres = p_thres)
    #no majority_voting
    if not majority_voting:
        return predictions
    if predictions.cell_count <= 50:
        logger.warn(f"⚠️ Warning: the input number of cells ({predictions.cell_count}) is too few to conduct proper over-clustering; no majority voting is performed")
        return predictions
    #over clustering
    over_clustering = _return_over_clustering(predictions, over_clustering, use_GPU)
    #majority voting
    predictions.majority_vote(over_clustering, min_prop = min_prop)
    #return
    return predictions

def hier_annotate(filename: Union[AnnData, str] = "",
                  model: Optional[Union[str, HierModel]] = None,
                  transpose_input: bool = False,
                  gene_file: Optional[str] = None,
                  cell_file: Optional[str] = None,
                  majority_voting: bool = False,
                  over_clustering: Optional[Union[str, list, tuple, np.ndarray, pd.Series, pd.Index]] = None,
                  use_GPU: bool = False,
                  min_prop: float = 0.0,
                  compute_conf: bool = True,
                  label_source: str = 'predicted_labels',
                  predict_along_path: bool = False) -> classifier.HierAnnotationResult:
    """
    Run hierarchical celltyping and (optional) majority voting to annotate the input dataset.

    Parameters
    ----------
    filename
        Path to the input count matrix (supported types are csv, txt, tsv, tab and mtx) or AnnData (h5ad).
        If it's the former, a cell-by-gene format is desirable (see `transpose_input` for more information).
        Also accepts the input as an :class:`~anndata.AnnData` object already loaded in memory.
        Genes should be gene symbols in order to use the default model. Non-expressed genes are preferred to be provided as well.
    model
        Hierarchical model used to predict the input cells. Default to using the `'Human_Tissue_Immune_LCPN.pkl'` model if not provided.
        Can be a :class:`~celltypist.models.HierModel` object, the path to the desired model file, or the model name.
        To see all available models and their descriptions, use :func:`~celltypist.models.models_description`.
    transpose_input
        Whether to transpose the input matrix. Set to `True` if `filename` is provided in a gene-by-cell format.
        (Default: `False`)
    gene_file
        Path to the file which stores each gene per line corresponding to the genes used in the provided mtx file.
        Ignored if `filename` is not provided in the mtx format.
    cell_file
        Path to the file which stores each cell per line corresponding to the cells used in the provided mtx file.
        Ignored if `filename` is not provided in the mtx format.
    majority_voting
        Whether to refine the predicted labels by running the majority voting classifier after over-clustering.
        (Default: `False`)
    over_clustering
        This argument can be provided in several ways:
        1) an input plain file with the over-clustering result of one cell per line.
        2) a string key specifying an existing metadata column in the AnnData (pre-created by the user).
        3) a python list, tuple, numpy array, pandas series or index representing the over-clustering result of the input cells.
        4) if none of the above is provided, will use a heuristic over-clustering approach according to the size of input data.
        Ignored if `majority_voting` is set to `False`.
    use_GPU
        Whether to use GPU for over clustering on the basis of `rapids-singlecell`. This argument is only relevant when `majority_voting = True`.
        (Default: `False`)
    min_prop
        For the dominant cell type within a subcluster, the minimum proportion of cells required to support naming of the subcluster by this cell type.
        Ignored if `majority_voting` is set to `False`.
        Subcluster that fails to pass this proportion threshold will be assigned `'Heterogeneous'`.
        (Default: 0.0)
    compute_conf
        Whether to compute confidence scores (i.e., prediction probabilities) for each query cell at each hierarchical level.
        (Default: `True`)
    label_source
        The attribute from which to retrieve cell type labels for confidence scoring. Must be one of `'predicted_labels'` or `'majority_voting'`.
        (Default: `'predicted_labels'`)
    predict_along_path
        Whether to predict along all branches of the LCPN tree. If ``True``, every child branch is evaluated for every query cell, and the decision and probability matrices are populated for all valid cell types. If ``False``, each node selects its highest-probability child and prediction continues only along that branch, skipping the other branches and saving computation time. This argument has no effect for LCL models.
        (Default: ``False``)

    Returns
    ----------
    :class:`~celltypist.classifier.HierAnnotationResult`
        A :class:`~celltypist.classifier.HierAnnotationResult` object. Important attributes within this class are:
        1) :attr:`~celltypist.classifier.HierAnnotationResult.predicted_labels`, individual prediction results at each level.
        2) :attr:`~celltypist.classifier.HierAnnotationResult.over_clustering`, over-clustering result of the input cells.
        3) :attr:`~celltypist.classifier.HierAnnotationResult.majority_voting`, majority-voted prediction results at each level.
        4) :attr:`~celltypist.classifier.HierAnnotationResult.decision_matrix`, dictionary of decision matrices at each level.
        5) :attr:`~celltypist.classifier.HierAnnotationResult.probability_matrix`, dictionary of probability matrices at each level.
        6) :attr:`~celltypist.classifier.HierAnnotationResult.conf_score`, confidence scores at each level.
        7) :attr:`~celltypist.classifier.HierAnnotationResult.adata`, AnnData representation of the input data.
        8) :attr:`~celltypist.classifier.HierAnnotationResult.tree`, Tree representation of the input cell type hierarchy.

    """
    #load model
    if isinstance(model, Model):
        raise TypeError(
                f"🛑 A flat model is provided, whereas `celltypist.hier_annotate` only supports hierarchical model annotation")
    hi_classifier = model if isinstance(model, HierModel) else HierModel.load(model)
    #construct HierClassifier class
    clf = classifier.HierClassifier(filename = filename, model = hi_classifier, transpose = transpose_input, gene_file = gene_file, cell_file = cell_file)
    #predict
    hier_predictions = clf.celltype(reshape_lcpn = True, predict_along_path = predict_along_path)
    #majority_voting
    if majority_voting:
        if hier_predictions.cell_count <= 50:
            logger.warn(f"⚠️ Warning: the input number of cells ({hier_predictions.cell_count}) is too few to conduct proper over-clustering; no majority voting is performed")
        else:
            over_clustering = _return_over_clustering(hier_predictions, over_clustering, use_GPU)
            hier_predictions.majority_vote(over_clustering, min_prop = min_prop)
    #conf_score
    if compute_conf:
        hier_predictions.compute_conf_score(label_source = label_source)
    #return
    return hier_predictions
