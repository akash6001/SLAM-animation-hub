# SLAM animation hub

An interactive, browser-based hub of **83 robot mapping, localisation and exploration methods**. Each method runs live in a randomly generated maze, with sliders for its main parameters so you can see how they affect accuracy and speed. Every page also has short notes on the theory, the key formulas, and small animations of the simpler concepts.

It is plain HTML, CSS and JavaScript. There is no build step and nothing to install.

## Features

- **Live simulations.** Every method runs in the browser on a canvas, with readouts and plots of error, uncertainty, coverage and timing.
- **Tunable parameters.** Change a slider and watch the effect straight away. Parameters that change the setup restart the run.
- **Theory and maths.** Each page has a short explanation, step-by-step procedure, formulas (rendered with KaTeX), and a table of the matching settings in real libraries such as GMapping, Cartographer, slam_toolbox, ORB-SLAM and explore_lite.
- **Concept animations.** Small visualisations of ideas such as resampling, information gain and frontier detection.
- **Maze sandbox.** Generate a random maze, then drive the robot yourself (arrow keys, WASD or click a goal), let it follow an automatic tour, or let it explore on its own with frontier exploration. You can swap in any of the 61 maze-based methods and compare them in the same world.
- **Four colour themes.** Aluminium, Paper, Cutting mat and Blueprint, each with light and dark versions. Your choice is remembered.
- **Works on phones.** The layout adapts to small screens and respects reduced-motion settings.

## Methods by category

| | Category | Examples |
|---|---|---|
| A | Probabilistic filters | Kalman, EKF, UKF, particle filter (MCL/AMCL) |
| B | Filter-based SLAM | EKF-SLAM, FastSLAM, GMapping |
| C | Graph and optimisation SLAM | Pose graphs, bundle adjustment, iSAM2 |
| D | LiDAR scan matching | ICP, NDT, LOAM |
| E | Visual SLAM and odometry | ORB-SLAM, LSD-SLAM, DSO, VIO |
| F | Map representations | Occupancy grids, OctoMap, TSDF |
| G | Global localisation and place recognition | Kidnapped robot, Scan Context, fiducials |
| H | Dead reckoning | Wheel, inertial, visual and LiDAR odometry |
| I | Learning-based SLAM | Neural implicit and learned odometry |
| J | Multi-robot and collaborative SLAM | Map merging, distributed SLAM |
| K | Sensor fusion frameworks | robot_localization, factor-graph fusion |
| L | Exploration and active SLAM | Frontier, next-best-view, active SLAM, multi-robot exploration |

## Running it

Open `index.html` in a modern browser (Chrome, Edge, Firefox or Safari). An internet connection is needed for the fonts and the formula renderer; everything else runs locally.

If your browser blocks local files, serve the folder instead:

```
cd SLAM-animation-hub
python3 -m http.server 8000
```

Then visit <http://localhost:8000>.

## Hosting on GitHub Pages

1. Push this folder to a public GitHub repository.
2. In the repository, open **Settings › Pages**.
3. Set the source to the `main` branch and the `/ (root)` folder, then save.

After a minute the hub is live at `https://<your-username>.github.io/<repository-name>/`.

## Project structure

```
index.html          Page layout, styles and theme picker
js/core.js          Shared maths, maze generator, robot simulator, colour palettes
js/minis.js         Concept animations shared across pages
js/eng-*.js         Simulation engines (filters, SLAM, LiDAR, visual, maps, fusion, exploration, ...)
js/content-*.js     Method pages: theory, formulas, parameters and library tables, grouped by category
js/app.js           Navigation, page rendering, the sandbox and controls
```

## Notes

- The simulations are simplified, 2D teaching models. They show how each method behaves and how its parameters trade off, but they are not reference implementations.
- Results vary from maze to maze. Use **New maze** or change the seed to see the spread.

## License

MIT, see [LICENSE](LICENSE).
