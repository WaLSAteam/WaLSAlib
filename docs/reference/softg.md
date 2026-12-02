# SoFTg reference

```python
from WaLSAlib import SoFTg
```

Classical segmentation is available with the base installation. Model, dataset, loss, training, prediction, and utility modules load on demand and require the `softg` extra where their dependencies are used.

## Segment granules

{{ api:SoFTg.segment_solar_granules }}

Returns `(labels, seeds, skeleton)` with the image shape. Read [classical segmentation](../modules/softg/segmentation.md) for units and processing stages.

## Underlying classical helpers

Access these through `SoFTg.granule_detection_lib`.

### Remove bright points

{{ api:SoFTg.remove_bright_points }}

### Compute a local dynamic threshold

{{ api:SoFTg.dynamic_threshold }}

### Clean and reconnect a lane mask

{{ api:SoFTg.clean_lane_mask }}

## UNet++ model

```python
net = SoFTg.model.UNetPlusPlus(n_channels=1, n_classes=2, scale=1)
```

{{ api:SoFTg.UNetPlusPlus }}

For prediction, match the architecture expected by the [checkpoint loader](../modules/softg/machine-learning.md#predict-with-matching-weights).

## Load weights for prediction

{{ api:SoFTg.load_trained_model }}

Constructs the bundled prediction architecture, loads compatible weights, sends the model to the supplied device, and returns it in evaluation mode. See [checkpoint requirements](../modules/softg/machine-learning.md).

## Process an input file

{{ api:SoFTg.run_inference }}

Reads FITS/NPY data, forms a single image (including median stacking for a cube), optionally enhances contrast, applies tiled inference and component cleanup, and writes masks. A three-dimensional input produces one mask from its median image.

## Command-line modules

```bash
python -m WaLSAlib._vendor.softg.train --help
python -m WaLSAlib._vendor.softg.predict --help
```

The [ML guide](../modules/softg/machine-learning.md) documents data layout, supported weights, preprocessing, outputs, and reproducibility. The desktop `SoFTg.label_tool` requires the `softg-gui` extra and a graphical display.
