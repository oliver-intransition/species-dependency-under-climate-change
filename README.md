Explored how two dependent species' distributions change under various future climate conditions.

Focusing on the blue sheep and snow leopard, I provide a method which first assesses their current distributions using presence data, before overlapping these and scoring regions of overlap. To do this, I generated pseudo-absence points within a defined geographic extent. I subsequently used binomial GLMs to correlate species presence/absence against all 19 bioclimatic viarables for the current distribution.

After assessing the performance of the model I applied a prevalence threshold to convert continuous probability predictions into binary presence/absence maps, and used this to create a binary overlap raster by summing presence/absence layers.

I designed a custome weighted overlap metric using the product of both species' probabilities, wieghted by individual probabilities, before then fitting a third 'interspecies' GLM to quantify the distributional dependency between snow leopards and blue sheep.

I projected both SDMs onto future climate layer to visually demonstrate the compound effect of climate change and the effect its has on other species.

This has particular relevance for conservation targeting individual species, such as the snow leopard, and highlights the importance of integrating the full life history and ecology of an animal into conservation planning.
