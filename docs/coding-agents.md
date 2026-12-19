# Use unwrap with a coding agent

Open a coding agent (Claude Code, Codex, Cursor, GitHub Copilot or similar)
in the folder that holds your data, and paste this prompt.

## Copyable prompt

```text
Help me analyse my circular data with unwrap.

Install its Agent Skill in this project with
  npx skills add jgraving/unwrap --skill unwrap-circular-analysis
If you can't install skills, read and follow
skills/unwrap-circular-analysis/SKILL.md in
https://github.com/jgraving/unwrap instead.

Then ask me what you need to know about my study, and stop at
each checkpoint for me to confirm.
```

That is all you need to do. The agent asks you about your question, your
data and your angle convention, then works through the data, the model,
the priors, the fit checks and the results, stopping for you to confirm
each step. If you already know the details, add them after the prompt,
for example: *"The data are in `trials.csv`. Headings are compass bearings
in degrees. I want to know whether the light treatment changes the
beetles' direction."*

## Check what comes back

Before relying on the results, check that the agent

- stated the angle convention (where zero points and which way is
  positive),
- named the worked example it adapted,
- reported divergences, R-hat and ESS, and showed the predictive checks,
- reported mean direction and concentration separately, in degrees and
  on the biological scale, and
- said which steps ran and which it skipped.

The [model chooser](choose-a-model.md), the
[visual regression guide](regression-basics.md) and
[Choosing priors](priors.md) explain the decisions behind each step.

## Other ways to give the agent unwrap's context

- **Docs as Markdown.** <https://circularstats.org/unwrap/llms.txt> indexes
  these docs for agents, and
  <https://circularstats.org/unwrap/llms-full.txt> is their full text in one
  file.
- **Working in the unwrap repository.** Agents read its `AGENTS.md`
  automatically. It maps the code and states the repository's rules.
