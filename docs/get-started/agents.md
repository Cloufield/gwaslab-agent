<span id="gwaslab-agent-skill"></span>

# Agent setup

## Ask your agent to install GWASLab

Copy this prompt into your coding agent.

```text
Install and set up GWASLab v5 for me.
Use my GWASLab v5 checkout and its Python 3.12 environment if available,
or clone https://github.com/Cloufield/gwaslab-agent.
From the checkout root, run python -m pip install -e '.[viz]'
where you run commands (not gwaslab, which is GWASLab 4.x).
Enable the gwaslab skill for this platform.
Verify with gwaslab-agent version and gwaslab-agent list topics, and check that
python -c "import gwaslab_agent; print(gwaslab_agent.__file__)" points into the checkout.
If my home directory is not writable, set GWASLAB_AGENT_DATA_DIR to a writable
absolute path and GWASLAB_AGENT_CONFIG to config.json inside it.
Tell me if any step needs my confirmation.
```

## Install manually

Platform-specific steps are available in the
[manual installation guide](agents/install.md){ #install-the-skill }.

[Example prompts](agents/examples.md){ #example-prompts } · [Skill reference](agents/reference.md)
