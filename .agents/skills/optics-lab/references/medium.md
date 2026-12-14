# Extinction and exposure

For a uniform path use `schema extinction`. The output is 1 − exp(−kL) with length converted to metres. Use a coefficient at the probe wavelength and state the medium conditions. Zero length must give zero removal. Scattering can redirect energy to other directions.

For a sampled trace use `schema exposure`. Normalize the transmitted probe by the unobstructed signal after subtracting detector offset and independently measured emission. Investigate out-of-range values before using a passive model. Keep the original data and document any processing.

Use times in seconds relative to the exposure start. The model integrates 1 − T between ordered samples, assuming linear interpolation and a constant probe. Dividing this integral by exposure time gives the minimum fraction removed. The maximum assumes total blockage throughout the missing time. Only a complete trace determines a unique mean under these assumptions.

In `examples/exposure.json` the triangular dip gives 1 ms of equivalent blackout in 4 ms. Mean removal ranges from 25% to 75%. Do not infer persistence, repeatability or broadband response from a single trace.
