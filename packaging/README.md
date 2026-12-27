# How YAEMS gets to agents

`pack.py` turns the archives of the `release` workflow into packages. It publishes nothing. The workflow runs it, installs the result on each system and keeps the files for a few days.

| Way in | Made from | What people type |
|---|---|---|
| npm, the main one | `npm/yaems.js` and one package for each system, which only holds the program | `claude mcp add --scope user yaems -- npx -y @remdemango/yaems mcp`, or the same `command` and `args` in any MCP client |
| Claude Code plugin | `plugin/` and `.claude-plugin/marketplace.json` at the root of the repository | `/plugin install yaems --marketplace quarterwave0/yaems`; adds a short guide to the tools |
| Claude Desktop | `yaems-<system>.mcpb` | double-click |
| MCP registry | `server.json` | found by clients that search it; points to npm |

To try the plugin before anything is public: `claude --plugin-dir packaging/plugin`, with the packages installed from `npm/*.tgz`.

## Going public, in this order

Each step is final in its own way (npm never lets a version be used twice), so none runs by itself.

1. The version in `Cargo.toml`; `pack.py` stops if the other files name another.
2. Make the repository public and push the tag, which makes the release with its archives.
3. `npm publish` for each file in `npm/`, the three for the systems first and `remdemango-yaems` last. Needs an npm account with two-factor login. Run it on files outside your home folder, as npm shows their full path to everyone. A new package can take some minutes to appear. The main one has a scope because npm refuses `yaems` as too similar to `yaml` and `yargs`.
4. Attach the `.mcpb` files to the release.
5. `mcp-publisher login github`, then `mcp-publisher publish packaging/server.json`. It checks `mcpName` in the npm package.

## Later versions

The `npm` job of the `release` workflow publishes them after a maintainer approves it on GitHub. Before the first time, open the settings of each of the four packages on npmjs.com and name this repository, the workflow `release.yml` and the environment `npm` as trusted publisher. npm drops that again if nothing is published within two days, so do it when a version is ready. Then raise the version, push the tag and approve.
