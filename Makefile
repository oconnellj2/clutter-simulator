# uv runs every tool. In Nix the tools are already on the path, so flake.nix sets RUN to nothing.
RUN ?= uv run --locked

# These take what follows as their input, as in: make run s_01294501. It also works as: make run ID=s_01294501.
COMMANDS := find run fetch validate cache
ifneq ($(filter $(firstword $(MAKECMDGOALS)),$(COMMANDS)),)
ID ?= $(wordlist 2,$(words $(MAKECMDGOALS)),$(MAKECMDGOALS))
# Without a rule for them, make would look for a way to build the inputs.
INPUTS := $(filter-out $(firstword $(MAKECMDGOALS)),$(MAKECMDGOALS))
.PHONY: $(INPUTS)
$(INPUTS): ; @:
# This one is for inputs in quotes, as in: make find "Olympus Mons".
%: ; @:
Makefile: ;
endif

.DEFAULT_GOAL := help
.PHONY: help find simulate $(COMMANDS) setup check lint format test test-archive fixtures upgrade nix

help: ## Show this list
	@awk '/^##@/ {printf "\n%s\n", substr($$0, 5)} \
		/^[a-z-]+:.*## / {split($$0, a, ":.*## "); printf "  make %-13s %s\n", a[1], a[2]}' Makefile

##@ Simulate

find: ## Find observations: make find Olympus Mons SINCE=2007 UNTIL=2009
	@$(RUN) simc find $(if $(ID),'$(subst ','\'',$(ID))') $(if $(BODY),--body $(BODY)) $(if $(NEAR),--near $(NEAR)) $(if $(WITHIN),--within $(WITHIN)) \
		$(if $(SINCE),--since $(SINCE)) $(if $(UNTIL),--until $(UNTIL))

run: ## Simulate an observation: make run s_01294501
	$(if $(ID),,$(error Which observation? For example: make run s_01294501))
	@for id in $(ID); do $(RUN) simc run $$id || exit; done

fetch: ## Only download the inputs: make fetch s_01294501, or make fetch moon
	$(if $(ID),,$(error Which observation? For example: make fetch s_01294501))
	@$(RUN) simc fetch $(ID)

validate: ## Compare with NASA's own simulation or the radar image: make validate s_01294501
	$(if $(ID),,$(error Which observation? For example: make validate s_01294501))
	@$(RUN) simc validate $(ID)

simulate: ## Use your own files: make simulate CONFIG=sharad_fpb TRACK=file TERRAIN=file
	$(if $(and $(CONFIG),$(TRACK),$(TERRAIN)),,$(error Give CONFIG, TRACK and TERRAIN))
	@$(RUN) simc "$(CONFIG)" -n "$(TRACK)" -d "$(TERRAIN)" -o output

cache: ## Look after the downloads: make cache list, path, verify or clear
	@$(RUN) simc cache $(or $(ID),list)

##@ Work on the code

# Left out for the commands above, so that a place like Nix Olympica does not start a build.
ifeq ($(filter $(firstword $(MAKECMDGOALS)),$(COMMANDS)),)
setup: ## Install everything, and the pre-commit hooks
	uv sync --locked
	uv run --locked pre-commit install

check: lint test ## Lint and test

lint: ## Check style and types
	$(RUN) ruff check
	$(RUN) ruff format --check
	$(RUN) mypy

format: ## Fix style
	$(RUN) ruff check --fix
	$(RUN) ruff format

test: ## Run the tests that need no network
	$(RUN) pytest

test-archive: ## Test whole observations against the archives of NASA and JAXA
	$(RUN) pytest -m network

fixtures: ## Rebuild the test data with the original simc
	uv run tests/make_fixtures.py

upgrade: ## Update all packages to their latest versions
	uv lock --upgrade
	uv sync
	if command -v nix; then nix flake update; fi

nix: ## Build and check everything in Nix
	nix flake check --print-build-logs

endif
