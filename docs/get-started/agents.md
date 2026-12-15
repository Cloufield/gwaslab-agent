<span id="gwaslab-agent-skill"></span>

# Agent setup

## Ask your agent to install GWASLab

Copy this prompt into your coding agent.

```text
Install and set up GWASLab v5 for me.
In a Python 3.12+ environment where you run commands, run
pip install -U "gwaslab-agent[viz]" (not gwaslab, which is GWASLab 4.x).
If I already have a GWASLab v5 checkout and environment, use those instead.
Enable the gwaslab skill for this platform, from the folder
plugins/gwaslab-agent/skills/gwaslab/ of https://github.com/Cloufield/gwaslab-agent.
Verify with gwaslab-agent version and gwaslab-agent list topics.
If my home directory is not writable, set GWASLAB_AGENT_DATA_DIR to a writable
absolute path and GWASLAB_AGENT_CONFIG to config.json inside it.
Tell me if any step needs my confirmation.
```

## Install manually

Platform-specific steps are available in the
[manual installation guide](agents/install.md){ #install-the-skill }.

[Example prompts](agents/examples.md){ #example-prompts } · [Skill reference](agents/reference.md)
