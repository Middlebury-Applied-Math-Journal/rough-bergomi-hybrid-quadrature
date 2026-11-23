# Accuracy and Efficiency in Rough Volatility: Numerical Methods for the Rough Bergomi Model

Volatility describes the standard deviation of price of financial assets from their long term average. More volatility means more risk, but also more opportunities, so modeling them is a key factor in building any assent pricing model. Majority of classical models such as the Black Scholes enforce the assumption of idealized Brownian Motion when prescribing the volatility paths. However, that approach doesn’t accurately reflect the real world data. This paper will focus on a different volatility model, the Rough Bergomi model, which allows us to calculate volatilities that are rougher and thus more realistic. At the same time, rougher paths create significant computational challenges that require particular numerical methods to navigate these obstacles. The key question will be about the trade off between efficiency and accuracy when computing numerical solution for the Bergomi model. More specifically we will provide guidance on choosing the best numerical algorithm for a particular volatility calculation and support it with numerical experiments highlighting the effects of key parameters in this decision making process. 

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

