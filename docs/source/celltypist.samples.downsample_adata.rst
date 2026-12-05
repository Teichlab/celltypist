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
their cells. Downsampling reduces the number of training cells. Selecting
highly variable genes reduces the number of features. Assess either choice on
held-out data if your reference has heterogeneous cell types.
