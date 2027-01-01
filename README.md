# works

Home repository for `aska-physical` hardware projects, certificate suites, and procurement gates, set up under [aska-physical/dock#11](https://github.com/aska-physical/dock/issues/11).

## Layout

- `certs/<area>/<suite>/` — machine-checked engineering and physical-law certificate suites, imported unsquashed with full commit history and anchored by `preserve/certs/*` tags.
- `projects/` — hardware project folders as they migrate in from standalone repositories.
- `gates/` — procurement and verification gates.
- `catalog.json` and `MAP.md` — machine-readable and human-readable catalogues of everything held here.
- `docs/` — static project site: an illustrated index of the public hardware studies, with sources and limits.

## Licencing

Each folder carries its own `LICENSE` file and keeps its original terms. Certificate suites under `certs/` are open-source (`Apache-2.0` or `MIT`, recorded per suite in `catalog.json` and in each suite's own `LICENSE`). Folders without a `LICENSE` file grant no reuse rights until an explicit licence is added.
