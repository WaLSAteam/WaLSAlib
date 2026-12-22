# PoreBoundary API

See the [method guide](../pore_boundary.md) for coordinates, units, assumptions, outputs and scientific references. Signatures and defaults below are generated from the Python implementation.

## PoreBoundary.extract_boundary

Trace a chosen or automatically estimated intensity threshold. Returns `BoundaryResult` with `boundary` (N by 2, x and y), `mask` (Boolean image), `centroid` and `threshold`.

{{ api:PoreBoundary.extract_boundary }}

## PoreBoundary.CoreTrackingConfig

{{ api:PoreBoundary.CoreTrackingConfig }}

## PoreBoundary.BoundaryConfig

{{ api:PoreBoundary.BoundaryConfig }}

## PoreBoundary.normalise_intensity

{{ api:PoreBoundary.normalise_intensity }}

Returns the clipped normalised image and its lower and upper intensity levels.

## PoreBoundary.local_core_contrast

{{ api:PoreBoundary.local_core_contrast }}

Returns the core-relative intensity coordinate `J` and background-fit diagnostics.

## PoreBoundary.segment

{{ api:PoreBoundary.segment }}

## PoreBoundary.segment_sequence

{{ api:PoreBoundary.segment_sequence }}

## PoreBoundary.radial_signal

Convert one or several measured boundaries to `RadialSignal`. Its `radii` array has shape `(time, angle)`, `angles_rad` contains the angular grid, and `centres`, `valid`, `messages`, `intersection_counts` and `times_s` describe the sampling and quality. See the [radial signal guide](../pore_boundary.md#convert-boundaries-to-a-radial-signal).

{{ api:PoreBoundary.radial_signal }}

## PoreBoundary.boundary_movie

{{ api:PoreBoundary.boundary_movie }}
