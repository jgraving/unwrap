# Rules for presenting the example notebooks

These rules apply to every example notebook, in Python and in R. The reader is a biologist who knows some statistics. They have not seen our code, our earlier models or our test runs.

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
- Tables describe each parameter in words, for example "Between locusts, κ_μ: order". The name in the code goes in a separate column.
- Use names from the code in the text only when the reader needs them to follow the code.
- Do not print the source of a function or a Stan program (`inspect.getsource`, `readLines`). On the website, its name in the code opens the source.
- Show the code that defines a model or makes a figure. Fold the setup code, and keep long helper functions in the study's modules.

## Links to the guide

- Explain a general topic once, in the guide, and link to it from every notebook. Examples are rediscretization, link functions, choosing priors, posterior predictive checks, leave-one-individual-out and integrating out mean directions.
- If two notebooks need the same explanation and the guide has no page for it, write the page.
- A notebook adds only what differs from the guide, with one sentence of context before the link.
- Use the terms of the guide, such as "rediscretize", and cite the original papers for methods.

## Language

- Write short, direct sentences with ordinary technical words.
- Name things instead of pointing at them. Avoid "both", "the two" or "these quantities" when the reader has to work out what is meant.
- When you compare, say what is compared, in which direction and by how much. "Similar" is not enough.
- State a result with its numbers and its interval, and then say what it means for the animals.
- Do not claim more than the model shows, for example about the mechanism.

| Avoid | Write |
| --- | --- |
| Each locust keeps its own mean direction more closely | The headings of each locust vary less around its mean direction |
| Both quantities rise with order | The mean resultant length increases with order, within and between locusts |
| Each locust is left out in turn | We remove one locust, fit the model to the others, and repeat this for every locust |
| We average over both | The score integrates over the mean direction and the concentration of the new locust |
| With a log link there, no effect changes sign | With a log link for κ_μ, the direction of every effect stays the same |
| A formula can't say that, so we used PyMC | Bambi does not support a continuous effect on κ_μ, so we fit this model in PyMC |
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
- [ ] The Python and R pages have the same structure, text and figures
