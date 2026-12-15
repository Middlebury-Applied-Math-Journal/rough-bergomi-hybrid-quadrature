# Accuracy and Efficiency in Rough Volatility: Numerical Methods for the Rough Bergomi Model

Volatility describes the standard deviation of price of financial assets from their long term average. More volatility means more risk, but also more opportunities, so modeling them is a key factor in building any asset pricing model. Majority of classical stochastic volatility models enforce the assumption of idealized Brownian Motion when prescribing the volatility paths. However, that approach doesn’t accurately reflect the real world data. This paper will focus on a different volatility model, the Rough Bergomi model, which allows us to simulate volatility paths that are rougher and thus more realistic. At the same time, rougher paths create significant computational challenges that require particular numerical methods to navigate these obstacles. The key question will be about the trade off between efficiency and accuracy when computing numerical solution for the rough Bergomi model. More specifically we will provide guidance on choosing the best numerical algorithm for a particular volatility calculation and support it with numerical experiments highlighting the effects of key parameters in this decision making process.

## Required files structure

- `README.md` — this file
- `pdf/` — location for the final PDF paper
- `bio/` - location for your bio information and image
- `experiment_data/` - location for all the .mat files that are used for plotting generated with codes from `experiment_data_generation/`
- `experiment_data_generation/` - location for all the codes that are used to conduct the key numerical experiments and generated the data
- `figure_generating_code/` - location for all the codes used to generate the figures included in the paper
- `figures/` - location for all the figures used in the paper in different formats including .png and .pdf
- `function/` - location for all the functions used in the analysis
- `tables/`- location for all the tables displayed in the paper

## Recommended structure of using the files 
The key consideration for this repository is that the files have to be used in a correct order as to ensure all the methods use common numbers we draw the Brownian increments once and then use them within other functions. Below is the suggested order:
1. myBrownianNois.m: to generate raw random numbers
2. myCovBLP.m: to calculate the covariance matrix for the near field BLP
3. myBLP.m to: to generate the Brownian increments and BLP paths
4. myCovChol.m: to generate the exact matrix
5. myChol.m: to compute the paths simulated with Cholesky, here we use the Brownian increments
6. myRiemann.n: to compute the paths simulated with Riemann, here we also use the Brownian increments

## Packages Required 
To conduct the validations we require the installation of the Statics and Machine Learning Toolbox linked below 
https://www.mathworks.com/products/statistics.html

## Repositories Used
The code was created with the guidance of the repository of by Mikkel Bennedsen: https://github.com/mbennedsen/ HybridScheme. MATLAB code accompanying Bennedsen, Lunde, and Pakkanen (2017), written by the paper’s first author. The repo contains function files that served as a guidance for replicating the BLP algorithm.

The FFT code was written with the guidance of the following website: https://www.dsprelated.com/freebooks/mdft/

## AI Use Statement 
Claude was used during this project in the following ways:
- Generating TicZ figures in Latex, namely the discretization figure
- Helping with Latex formating
- Debugging the MATLAB code and formatting the figures
- Adding validations to the user written functions
- Providing assistance with understanding complex literature on the subject
- Spelling, grammar, punctuation, and notation consistency check

