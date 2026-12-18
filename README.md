# Camera projection and depth simulation

How does a change in viewpoint affect a projected surface? Two MATLAB functions render a synthetic scene of four million samples using a pinhole camera and a depth buffer.

| Front view | Third camera |
| --- | --- |
| ![Front projection](examples/IM_Rcam1_RGB_f5.jpg) | ![Side projection](examples/IM_Rcam3_RGB_f5.jpg) |
| **Cartesian depth** | **Radial range** |
| ![Depth along the camera axis](examples/Fig2_Cartesian_Depth.png) | ![Distance from the camera](examples/Fig3_Radial_Depth.png) |

## Run in MATLAB or GNU Octave

```matlab
render_views(false)
[Z, R] = render_depth(false);
disp([Z(390,321), R(390,321)])
```

The functions save six camera views and two grayscale depth maps in `results/`. Passing `false` keeps the run headless. Pass `true` in MATLAB to display interactive figures. No input images are required.

[render_views.m](render_views.m) varies focal length, camera pose and colour encoding. [render_depth.m](render_depth.m) processes the surface in strips and retains the closest sample at each pixel. Z measures depth along the optical axis. R measures the Euclidean distance from the camera centre. Missing pixels contain infinity. Each preview uses its own normalization.

## Numerical check

GNU Octave 11.3 produced 243,184 occupied pixels in each 640 × 480 map. At row 390, column 321, Z was 1,199.84 mm and R was 1,531.64 mm. The function checks that both maps cover the same pixels and that range is at least as large as axial depth.
