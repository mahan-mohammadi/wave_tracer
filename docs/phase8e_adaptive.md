# Phase 8E — Adaptive sampling of the irradiance cache

The Phase 5h scenes are unchanged. `--wave adaptive --wave-tol 0.005` enables independent 8x8 grid tiles, with exact corner, edge midpoint and center probes. Tiles split along their longer axis if any RGB or stored spectral channel exceeds the tolerance relative to its estimated peak. Exact probes are memoized; accepted tiles interpolate unsampled points. The existing dense cache and bilinear runtime lookup remain unchanged. The cache key distinguishes adaptive tolerance and the regular grid algorithm. The default remains regular cached mode.

This is a sampled error estimator, not a certified error bound: it can miss rapid oscillations, shadow boundaries or narrow peaks. Use a sufficiently fine target grid and compare with regular/direct evaluation for new optical scenes. No reduction in dense cache memory is claimed. RGB-only adaptive peak luminance is approximate because negative RGB values are clipped. The adaptive tolerance is not a guarantee of maximum error.

On the original double-slit scene, spectral mode, 200x50 grid, tolerance 0.005: 4891/10000 exact evaluations, 11.8 s build, 6.0 s render (480x300, 128 SPP, depth 5, eight OpenMP threads). Compared with the existing Phase 8D full-grid cache, peak-normalized per-channel RMSE is 0.04447% RGB and 0.05031% spectral; maximum 0.69960% RGB and 0.80660% spectral. These errors are relative to the regular cache at the same nodes, not to an independently exact physical solution. Full legacy suite not executed.

Run `make -j8`, `./build/test_adaptive`, or:

```
OMP_NUM_THREADS=8 ./build/wr_render scenes/double_slit.scene renders/adaptive.ppm --integrator spectral --wave adaptive --wave-tol 0.005 --cache-step 0.0002 --cache renders/adaptive.cache --spp 128 --size 480 300 --depth 5
```
