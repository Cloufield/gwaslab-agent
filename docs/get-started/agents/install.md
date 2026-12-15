<span id="install-the-skill"></span>

# Install for your agent

To have your agent handle setup, [copy the installation prompt](../agents.md#ask-your-agent-to-install-gwaslab).
To install manually, follow the steps below.

## Install GWASLab v5

Install GWASLab v5 from PyPI in the Python 3.12+ environment where your agent runs
commands. The package is `gwaslab-agent`; `gwaslab` is GWASLab 4.x. Add extras for what
you need, e.g. `[viz]` for plots or `[all]` (see [Install](../install.md)).

```bash
pip install -U "gwaslab-agent[viz]"
```

In that environment, check that the CLI is available. `gwaslab-agent version` prints the
installed version, and `list topics` returns a JSON result listing the guide topics.

```bash
gwaslab-agent version
gwaslab-agent list topics
```

To run the tutorial and examples, which read data from the repository, or to work on
GWASLab itself, use the [development checkout](../install.md#v5-development-checkout)
instead.

If the agent's home directory is read-only, set the
[data directory and registry](../install.md#data-directory-and-registry) to a writable
path in the environment where the agent runs commands.

## Connect your agent

=== "Claude Code"

    Install the GWASLab plugin from the Claude Code marketplace.

    ```text
    /plugin marketplace add Cloufield/gwaslab-agent
    /plugin install gwaslab-agent@gwaslab-agent
    ```

=== "OpenAI Codex"

    [Copy the skill folder](#copy-the-skill-folder) into `.agents/skills/` in your
    project or `~/.agents/skills/` for all projects. In the Codex CLI or IDE
    extension, mention `$gwaslab` in your prompt.
    See the [OpenAI skill docs](https://learn.chatgpt.com/docs/build-skills#where-codex-loads-local-skills).

=== "Cursor"

    [Copy the skill folder](#copy-the-skill-folder) into `.cursor/skills/` in your
    project or `~/.cursor/skills/` for all local projects. Open **Customize → Skills**
    to check that Cursor discovered `gwaslab`.
    See the [Cursor skill docs](https://cursor.com/docs/skills).

=== "DeepSeek Harness"

    **Install the GWASLab plugin.** In DeepSeek Harness, open **Plugins → Add plugin**.
    Enter the absolute path to `plugins/gwaslab-agent` inside your v5 checkout. Select
    **Install**, reopen Harness if prompted, and ask the agent to use the `gwaslab` skill.

    No packaged `gwaslab-dsh` plugin archive is published yet; install from the
    checkout path above.

    **Manual skill installation.** [Copy the skill folder](#copy-the-skill-folder) into
    `.dsh/skills/` at your project root or `~/.dsh/skills/` for all projects.
    See the [DeepSeek Harness skill docs](https://github.com/deepseek-ai/deepseek-harness/blob/master/packages/skill/skill-filesystem/README.md#roots-and-priority).

=== "Other agents"

    [Copy the skill folder](#copy-the-skill-folder) into the skills directory
    documented by your agent.

## Copy the skill folder

Clone the GWASLab repository if you need a checkout.

```bash
git clone --depth 1 --branch main https://github.com/Cloufield/gwaslab-agent.git
```

Copy the entire `plugins/gwaslab-agent/skills/gwaslab/` folder from the checkout
into the chosen skills directory. The installed `gwaslab/` folder should
contain both `SKILL.md` and `references/`.

## Try a prompt

Start a session in your agent and ask it to use GWASLab. Use an
[example prompt](examples.md) with your own input file.
