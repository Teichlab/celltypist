Downsampling function
-----------------------

.. autofunction:: celltypist.samples.downsample_adata

To cap the number of cells per type while retaining rarer types, sample before
training using the column that contains the training labels:

.. code-block:: python

   from celltypist.samples import downsample_adata

   reference = downsample_adata(
       adata, mode="each", n_cells=2_000, by="cell_type",
       random_state=0, return_index=False,
   )

Each observed type keeps at most 2,000 cells. Types with fewer cells keep all of
their cells. Downsampling reduces the number of training cells and can discard cell states within a type. Selecting highly
variable genes keeps fewer features and can remove useful lower-variance
markers. Assess either choice on held-out data. If the feature panel is already
fixed, leave ``feature_selection=False`` when training.
