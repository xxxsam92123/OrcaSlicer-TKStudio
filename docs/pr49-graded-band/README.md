# Graded top-interface band — preview screenshots

Screenshots taken from the Release build of this PR with the sample 3MF
(gap 0.12 mm, layer height 0.20 mm, top interface layers 3).

| file | content |
| --- | --- |
| `before_pr49_canvas_layer_148.png` | before: single 0.08 mm thin contact layer under 0.20 mm interface layers (previous behaviour) |
| `before_pr49_legend.png` | before: layer-height legend `0.24 / 0.20 / 0.08` |
| `after_canvas_layer_150.png` | after: three graded support interface layers at layer 150 |
| `after_legend.png` | after: layer-height legend `0.25 / 0.24 / 0.23 / 0.21 / 0.20` (0.24 is the pre-existing bridge/overhang wall extrusion-height tag, not a layer) |
| `after_main.png` | after: full preview window |
