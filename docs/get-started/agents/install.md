<span id="install-the-skill"></span>

# Install for your agent

To have your agent handle setup, [copy the installation prompt](../agents.md#ask-your-agent-to-install-gwaslab).
To install manually, follow the steps below.

## Install GWASLab v5

[Install the GWASLab v5 development checkout](../install.md#v5-development-checkout) in
the environment where your agent runs commands. In that environment, check that the
op-based CLI is available and that Python imports the package from your checkout.
The `list topics` command returns a JSON result listing the guide topics; the
`print` should show a path under `src/gwaslab_agent/` in the checkout.

```bash
gwaslab-agent version
gwaslab-agent list topics
python -c "import gwaslab_agent; print(gwaslab_agent.__file__)"
```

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
    Enter the absolute path to `plugins/gwaslab-agent` inside your v5 checkout, or to a local
    `gwaslab-dsh-0.1.0.tgz` plugin archive. Select **Install**, reopen Harness if prompted,
    and ask the agent to use the `gwaslab` skill. In the Harness CLI, the equivalent
    command for a local archive is:

    ```bash
    dsh plugin --profile tui add ./gwaslab-dsh-0.1.0.tgz
    ```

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
