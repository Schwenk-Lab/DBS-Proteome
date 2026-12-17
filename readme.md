## An atlas of the dried blood proteome

William Stauch<sup>#,a</sup>, Leo Dahl<sup>#,a</sup>, Annika Bendes<sup>a</sup>, María Bueno Álvez,
Maria Jesus Iglesias, Stefan Bauer, Philipp E. Geyer, David Kotol, Martin Zwahlen,
Kalle von Feilitzen, Fredrik Edfors, Olof Beck, Niclas Roxhed, Mathias Uhlén<sup>\*</sup>, and Jochen M Schwenk<sup>\*</sup>


This repository contains scripts and code used in the analysis of *An atlas of the dried blood proteome*.

<code>_targets.r</code>  
Contains the main analysis pipeline, using the R *targets* package for workflow management.

<code>functions_*.r</code>  
Scripts containing functions used in the pipeline for data prep, analysis, and plotting.

<code>load_data.r</code>  
Contains code for combining the data from the different platforms into one file before analysis.

<code>ggsave_multi.r</code>  
Helper function for saving multiple ggplot objects to a multipage PDF file.

<code>tidy_ml.r, tidy_ml_nested.r</code>  
Wrapper functions for performing machine learning analyses using the tidymodels framework.

<code>write_big_table.r</code>  
Saves results into a large supplementary file.

<hr>

<sub><sup>#</sup> contributed equally</sub>  
<sub>* corresponding author</sub>  
<sub><sup>a</sup> developed the code found here</sub>