Training function
-----------------------

.. autofunction:: celltypist.train

Training a model on a subset
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To train a new model for selected cell types, subset the reference cells and
fit a new classifier and scaler together. For example, after preparing
log1p-normalized expression at 10,000 counts per cell in ``adata.X``:

.. code-block:: python

   import celltypist

   keep = adata.obs["cell_type"].isin(["Type A", "Type B"])
   reference = adata[keep].copy()
   model = celltypist.train(
       reference, labels="cell_type", feature_selection=True, top_genes=200,
   )

This is an example of the feature-selection approach used for many built-in
models. The training data and exact settings vary by model. If you already
selected a feature panel, pass that subset as the input and set
``feature_selection=False``. If you selected genes after normalizing the
full expression matrix, also set ``check_expression=False`` because the
subset no longer contains the original total expression per cell.
