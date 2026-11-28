# Math-174---Final-Project
This project replicates the parameter estimation performed by Ekum et al. in the study "Dynamic model of covid-19 disease with exploratory data analysis."

## Description
Building off the work of Ekum et al. this project performs parameter estimations on the parameters of the model presented by the authors in their study. Numerical method techniques used in this project are cubic spline interpolation, Runge-Kutta method of order 4, and numerical optimization. Using nonlinear least squares and Gaussian maximum likelihood estimation, estimates are generated. 

## Getting Started

### Execute the Program
Execute the program by navigating to the `main.m` file. Running the code automatically shows the results of the estimation and the generated figures for the discussion.

### Organization of Repository
In the `Math 174 - Final Project` folder, you can find 3 subfolders. The `main.m` is can be found immediately in this folder. Helper functions for the parameter estimation, cubic spline interpolation, RK4, and others can be found in the `src` folder. The full data can be found in `data`. All figures used in the paper are in `figs`. The file tree for the repository can be seen below. 

```
├── data
│   └── italy_covid19_data.xlsx             # Used data set
├── figs
│   ├── Figure_1.png
│   ├── Figure_2.png
│   ├── Figure_3.png
│   ├── Figure_4.png
│   ├── Figure_5.png
│   └── Figure_6.png
├── src
│   ├── functions
│   │   ├── cubicSplineMatrix.m         # For cubic spline interpolation
│   │   ├── fitFullSQIRES.m             # Estimation of 7 parameters at once
│   │   ├── fitMetrics.m                # Compute regression metrics
│   │   ├── fullSQIRED.m                # Object for the models
│   │   ├── immunityLoss.m              # Compute $\delta$
│   │   ├── rateOfProgression.m         # Compute $\alpha_1, \alpha_2$
│   │   ├── rk4Systems.m                # RK4 
│   │   ├── showFigs.m                  # Generate comparison figs for results
│   │   └── splineEval.m                # Evaluate splines
│   └── processing
│       └── dataProcessing.m            # Extract data
└── main.m
```