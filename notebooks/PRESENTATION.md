# Rules for presenting the example notebooks

These rules apply to every example notebook, in Python and in R. The reader is a biologist who knows some statistics. They have not seen our code, our earlier models or our test runs.

**Use the technical term, and explain it.** Plain writing means that a term is explained, and never that it is replaced with something vaguer. See [Technical terms](#technical-terms).

## Order of the page

1. **Question and answer.** Open with the biological question, the experiment and a short box with what we found.
2. **Models at a glance.** List the models, one line each, with the question that each one answers. Say that they are different models of increasing complexity.
3. **Data.** Describe what was measured and what the experimenter set. Show the raw data and the observed summaries before any model.
4. **Models, from simple to complex.** One section per model (see below).
5. **Model comparison**, then **predictions**, then **checks against the data**.
6. **Biological interpretation**, then the paper figure.
7. **Technical notes**, only for what is specific to this example.

## Each model section

1. Use the question that the model answers as the title.
2. Say what the previous model could not show, and what this one adds. Write it as ordinary sentences, without a label such as "Why this model?".
3. Write the model as equations, and say in words what each parameter describes.
4. Give a table with every prior, its range on a readable scale and the reason for it. Repeat priors from earlier models, so that nobody has to look back.
5. Show the code that defines the model.
6. Show a table of the estimates and a figure with the observed values.
7. Say what the result means, what the model gets wrong, and how that leads to the next model.

## Models and parameters

- Always say which level a parameter describes. κ is the concentration of headings within an animal, and κ_μ is the concentration of mean directions between animals.
- Describe effects as part of the model: "We parameterize the model to allow κ_μ to vary with order". They are assumptions that we add.
- Say what a data point is. A mean direction calculated from all headings of a locust is not "one observation".
- Separate what is measured from what is set. Order and density are settings of the stimulus. They are not measured from the tracks.
- Say plainly what a package supports: "Bambi supports a separate κ_μ for each level of a categorical predictor, but not a continuous effect on κ_μ".
- Mention a test or an alternative model only if the reader can see it on the page and needs it for the conclusion.

## Figures

- Main figures show the **posterior predictive density**, separately within and between individuals. Derived quantities, such as alignment, belong in the posterior predictive checks.
- Show the observed values in the same figure as the estimates, as open markers in the color of the estimate they belong to.
- Show every comparison as a plot, not only as a table. This includes the model comparison.
- Describe a figure directly above it and call it "the figure below". Do not number figures by position ("the first figure").
- Use the same symbols, colors and names for the same quantity in every figure of the page.
- Use the right name for what is drawn. A mean direction with a length is a vector, not an arrow.
- Write captions that can be read alone: what is shown, at which predictor values, and what the interval is (90% HDI).

## Code and tables

- The text may only refer to a column, variable or function that the reader can see in a code cell or table nearby. If the text explains added columns, show a few rows of them.
- Tables describe each parameter in words, for example "Between individuals, κ_μ: order". The name in the code goes in a separate column.
- Use names from the code in the text only when the reader needs them to follow the code.
- Do not print the source of a function or a Stan program (`inspect.getsource`, `readLines`). On the website, its name in the code opens the source.
- Show the code that defines a model or makes a figure. Fold the setup code, and keep long helper functions in the study's modules.

## Links to the guide

- Explain a general topic once, in the guide, and link to it from every notebook. Examples are rediscretization, link functions, choosing priors, posterior predictive checks, leave-one-individual-out and integrating out mean directions.
- If two notebooks need the same explanation and the guide has no page for it, write the page.
- A notebook adds only what differs from the guide, with one sentence of context before the link.
- Use the terms of the guide, such as "rediscretize", and cite the original papers for methods.

## Technical terms

- Use the standard term of the field for every method, model and mechanism: ring attractor, circular Kalman filter, partial pooling, individual-level slope, mediator, mixture weight, bifurcation, optomotor response.
- Explain the term where it first appears on the page: what it is, how it works and what it does in this example. Then keep using the term.
- Never replace a term with a paraphrase, not even in a table or a caption. "A ring of neurons" is not an explanation of a ring attractor. It leaves out what makes it one: the recurrent connections that stabilize a single bump of activity.
- An explanation adds information. If a sentence says less than the term, it is too simple.
- Use the term that readers would search for, and that the cited papers use.
- Link to the [glossary](../docs/glossary.md) or the guide for statistical terms, in addition to the short explanation on the page.

| Too vague | Write |
| --- | --- |
| A ring of neurons with one bump of activity | A ring attractor: a recurrent network of heading-direction cells, in which cells with similar preferred directions excite each other and all others are inhibited, so that a single bump of activity is stable |
| The animal suddenly turns to one goal | The path bifurcates: above a critical angle between the goals, the animal commits to one of them |
| Locusts with few headings are estimated partly from the others | Partial pooling: locusts with few headings are estimated partly from the others |
| The part of the effect that acts through speed | The indirect effect, mediated by speed: the approach changes the speed, and the speed changes the headings |
| The share of directed bearings | The mixture weight of the von Mises component, which is the probability that a bearing comes from this component |

## Names of model components

Every component and parameter has one standard name. Use it where the reader looks things up: definitions, equations, tables, figure labels, captions, code comments and docstrings.

| Component or parameter | Symbol | Standard name | Say what it is | Also fine in prose |
| --- | --- | --- | --- | --- |
| The components of a von Mises–uniform mixture | | von Mises component, uniform component | They describe the directed and the undirected headings | Directed component, undirected component |
| The components of a mixture of two von Mises distributions | | Component 1, component 2 | Say which direction each one describes | The left and the right component |
| Probability that a heading comes from a component, before the heading is known | ω (`w` in the code) | Mixture weight of the von Mises component, or of component 1 | Say what a weight of 1 means, for example that all headings are directed | Weight, how often headings are directed |
| Probability that one observed heading came from a component, given its angle | P(z = 1 \| y) | Posterior component probability of the von Mises component | It is calculated for each heading, from the mixture weight and the density of each component at its angle. Say once that it is also called the responsibility | Probability that this heading came from the von Mises component |
| The same with equal prior odds, ω = 0.5 instead of the fitted weight | | Directedness of a heading, or posterior directedness | It compares how well the components explain the heading. 0.5 means equally well | How directed a step is |
| Direction around which headings cluster | μ | Mean direction, of an individual or of the population | | Preferred direction, average direction |
| How closely an individual's headings follow its mean direction | κ | Within-individual concentration | High κ means that the headings vary little | Precision, consistency |
| How closely the individuals' mean directions agree | κ_μ | Between-individual concentration | High κ_μ means that different individuals move in similar directions | Agreement between individuals |
| The concentration on a scale from 0 to 1 | R | Mean resultant length | Say whether it is within or between individuals | |
| The difference between an individual and the population | | Individual-level effect: an offset, or an individual-level intercept or slope | Say once that the mixed-model literature calls it a random effect | Group-, site- or animal-level effect, animal-specific offset |

- In prose, use the name that reads best, as long as it is clear which component or parameter it refers to: "the light makes the beetles agree on a direction", "sensory deprivation makes the bats less precise".
- Write "individual", not the species, in every figure, table and name of a quantity, also in the text: "within individuals", "between-individual concentration", "a typical individual", "17 individuals". Name the species in sentences about the animals themselves ("the beetles were tested ten times").
- Do not call individual-level effects "random". In a Bayesian model every parameter is a random variable. Keep the word where it is part of a name in Bambi or brms.
- Do not use a name that is wrong or that readers cannot look up: "directed fraction" for a mixture weight, "agreement R" for a mean resultant length, "random deviations" for offsets, "mode" for a component (a mode is a peak of a density).
- "Alignment" is for neighbors in a group at one moment, and for the mean cosine to a named direction ("alignment with the goal").
- A figure label for a mixture weight shows which component a weight of 1 stands for: "Mixture weight, p(directed)".
- The legend of a figure that compares a model with the data says only "Data" and "Model", and every such figure has this legend. The caption or the text says what each of them shows, with the interval.
- In a posterior predictive check, "Population level" marks panels that simulate individuals drawn from the fitted population, and "Individual level" marks panels that simulate each observed individual from its own parameters. The model is shown by its 90% HDI and the data by their observed value, without a bootstrap.
- Color a figure with the colors of its example (treatment, density, before and after). Keep titles to a few words.

## Language

- Write short, direct sentences. Keep the technical terms, and explain them (see above).
- Name things instead of pointing at them. Avoid "both", "the two" or "these quantities" when the reader has to work out what is meant.
- When you compare, say what is compared, in which direction and by how much. "Similar" is not enough.
- State a result with its numbers and its interval, and then say what it means for the animals.
- Do not claim more than the model shows, for example about the mechanism.
- Do not describe a model, a prior or a sampler as if it were a person. It does not know, see, learn, tell things apart or get told anything. Say what it does statistically: it estimates, predicts, represents, decomposes, weights or averages over. Common usage such as "the model predicts" is fine.

| Avoid | Write |
| --- | --- |
| Each locust keeps its own mean direction more closely | The headings of each locust vary less around its mean direction |
| Both quantities rise with order | The mean resultant length increases with order, within and between individuals |
| Each locust is left out in turn | We remove one locust, fit the model to the others, and repeat this for every locust |
| We average over both | The score integrates over the mean direction and the concentration of the held-out locust |
| With a log link there, no effect changes sign | With a log link for κ_μ, the direction of every effect stays the same |
| A formula can't say that, so we used PyMC | Bambi does not support a continuous effect on κ_μ, so we fit this model in PyMC |
| Two concentrations let the model tell the two sources of variation apart | The model decomposes the variation: it estimates the within-animal concentration and the between-animal concentration as separate parameters |
| The treatment turns the animals by 40° | The treatment causes the animals to rotate by 40° (a "turn" is a change of heading along a path, as in "turning angle") |
| The model is not told that locusts turn left and right | The priors contain no information about left and right turns |
| The model sees more data than there is | The likelihood counts correlated headings as independent, so the intervals are too narrow |
| The positive `kmu_slope[t_density]` shows | The slope of κ_μ for density is positive, so |

## Checks and saved fits

- Show the convergence checks of each fit in one line or table, and explain them only when one fails.
- Say when a fit is loaded from a saved file, and how many draws it has.
- End the interpretation with what the experiment and the model cannot show.

## Before a notebook is done

- [ ] Someone who has not seen the code can say why each model is fitted
- [ ] Every parameter, column and function in the text is visible on the page
- [ ] Every prior is listed with a reason
- [ ] Every number in the text matches the output of the last run
- [ ] Every general topic links to the guide
- [ ] Every method, model and mechanism has its standard name, with an explanation at first use
- [ ] The Python and R pages have the same structure, text and figures
