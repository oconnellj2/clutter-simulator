{
  description = "Surface clutter simulation for planetary sounding radars";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    pyproject-nix = {
      url = "github:pyproject-nix/pyproject.nix";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    uv2nix = {
      url = "github:pyproject-nix/uv2nix";
      inputs.pyproject-nix.follows = "pyproject-nix";
      inputs.nixpkgs.follows = "nixpkgs";
    };
    pyproject-build-systems = {
      url = "github:pyproject-nix/build-system-pkgs";
      inputs.pyproject-nix.follows = "pyproject-nix";
      inputs.uv2nix.follows = "uv2nix";
      inputs.nixpkgs.follows = "nixpkgs";
    };
  };

  outputs =
    {
      self,
      nixpkgs,
      pyproject-nix,
      uv2nix,
      pyproject-build-systems,
    }:
    let
      inherit (nixpkgs) lib;
      eachSystem =
        build:
        lib.genAttrs [ "x86_64-linux" "aarch64-linux" "aarch64-darwin" ] (
          system: build nixpkgs.legacyPackages.${system}
        );

      # The Python packages come from uv.lock, so uv and Nix always use the same versions.
      workspace = uv2nix.lib.workspace.loadWorkspace { workspaceRoot = ./.; };
      pythonSet =
        pkgs:
        (pkgs.callPackage pyproject-nix.build.packages { python = pkgs.python314; }).overrideScope (
          lib.composeManyExtensions [
            pyproject-build-systems.overlays.wheel
            (workspace.mkPyprojectOverlay { sourcePreference = "wheel"; })
          ]
        );
    in
    {
      packages = eachSystem (pkgs: {
        default = (pythonSet pkgs).mkVirtualEnv "simc" workspace.deps.default;
      });

      apps = eachSystem (pkgs: {
        default = {
          type = "app";
          program = lib.getExe' self.packages.${pkgs.stdenv.hostPlatform.system}.default "simc";
          meta.description = "Simulate radar surface clutter";
        };
      });

      devShells = eachSystem (pkgs: {
        default = pkgs.mkShell {
          packages = [
            pkgs.python314
            pkgs.uv
          ];
          env = {
            UV_PYTHON = lib.getExe pkgs.python314;
            UV_PYTHON_DOWNLOADS = "never";
          }
          // lib.optionalAttrs pkgs.stdenv.hostPlatform.isLinux {
            # Libraries that the Python wheels expect to find on the system.
            LD_LIBRARY_PATH = lib.makeLibraryPath pkgs.pythonManylinuxPackages.manylinux1;
          };
          shellHook = ''
            unset PYTHONPATH
            uv sync --quiet
            source .venv/bin/activate
          '';
        };
      });

      checks = eachSystem (pkgs: {
        tests =
          pkgs.runCommand "simc-tests"
            { nativeBuildInputs = [ ((pythonSet pkgs).mkVirtualEnv "simc-dev" workspace.deps.all) ]; }
            ''
              cp -r ${./.}/. . && chmod -R u+w .
              export HOME=$TMPDIR
              ruff check && ruff format --check && mypy && pytest -p no:cacheprovider
              touch $out
            '';
      });

      formatter = eachSystem (pkgs: pkgs.nixfmt);
    };
}
