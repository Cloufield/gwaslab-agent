# Install the skill

[Install GWASLab](../install.md) in the environment where the agent runs commands.
Run `gwaslab version` there and confirm it reports version 5.0 or later.

=== "Claude Code"

    ```text
    /plugin marketplace add Cloufield/gwaslab
    /plugin install gwaslab@gwaslab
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

    [Copy the skill folder](#copy-the-skill-folder) into `.dsh/skills/` at your
    project root or `~/.dsh/skills/` for all projects. Open a DeepSeek Harness
    session in your project and ask the agent to use the `gwaslab` skill.
    See the [DeepSeek Harness skill docs](https://github.com/deepseek-ai/deepseek-harness/blob/master/packages/skill/skill-filesystem/README.md#roots-and-priority).

=== "Manual install"

    [Copy the skill folder](#copy-the-skill-folder) into the skills directory
    documented by your agent.

## Copy the skill folder

Clone the GWASLab repository if you need a checkout.

```bash
git clone --depth 1 --branch main https://github.com/Cloufield/gwaslab.git
```

Copy the entire `plugins/gwaslab/skills/gwaslab/` folder from the checkout
into the chosen skills directory. The installed `gwaslab/` folder should
contain both `SKILL.md` and `references/`.
