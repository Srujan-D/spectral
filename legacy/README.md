# Historical experiments

These files preserve research integrations developed alongside the two optimizers. Their original environments are not part of the main build.

- [CommonRoad](commonroad) contains the original XML scenes and Python experiments. The former `temp.py` is now [replan_trapezoid.py](commonroad/replan_trapezoid.py). The former `cart_frenet.py` is [replan_cuboid.py](commonroad/replan_cuboid.py). They depend on older CommonRoad APIs and use the original file naming conventions.
- [Plots](plots) contains the earlier space-time and Cartesian plotting scripts. They expect existing `slt_3d.txt` or `x_y_path.txt` files in the build's `runs/` directory.
- [C++ experiments](src) and [additional headers](include/btrapz) include the ROS node, original makefile and standalone drivers. They retain historical paths and dependencies. Consult the [original layout](https://github.com/Srujan-D/spectral/tree/789853ff0d6bd5e43935bfa850ac6e0036c6db5c) when working with them.

For Python experiments that import `src`, use module syntax from the repository root, for example `python3 -m legacy.commonroad.replan_trapezoid`, after setting up the original dependencies. Run the two modes in separate build directories if you want to keep their frame outputs separate.
