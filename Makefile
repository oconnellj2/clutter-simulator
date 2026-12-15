# For work on the code. To use simc, see the README.
# uv runs every tool. In Nix the tools are already on the path, so flake.nix sets RUN to nothing.
RUN ?= uv run --locked

.DEFAULT_GOAL := help
.PHONY: help setup check lint format test validate fixtures upgrade nix

help: ## Show this list
	@awk -F ':.*## ' '/^[a-z]+:.*## / {printf "  make %-10s %s\n", $$1, $$2}' Makefile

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

validate: ## Compare whole observations with NASA's archive
	$(RUN) pytest -m network

fixtures: ## Rebuild the test data with the original simc
	uv run tests/make_fixtures.py

upgrade: ## Update all packages to their latest versions
	uv lock --upgrade
	uv sync
	if command -v nix; then nix flake update; fi

nix: ## Build and check everything in Nix
	nix flake check --print-build-logs
