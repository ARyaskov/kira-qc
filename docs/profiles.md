# QC profiles

## Tile coverage

The standard tile analysis compares each tile to the mean of tiles with
observations at the same cycle, then averages the deviations within each
reported base group. Groups with no observations on a tile are omitted. The
baseline gives equal weight to each covered tile and includes the current tile.
A cycle covered by a single tile cannot contribute evidence of a deviation.
Headers are evaluated through the end of the input.
