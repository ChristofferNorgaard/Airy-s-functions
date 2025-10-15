{
  description = "FLINT development environment";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs = { self, nixpkgs, flake-utils }:
    flake-utils.lib.eachDefaultSystem (system:
      let
        pkgs = nixpkgs.legacyPackages.${system};
      in
      {
        devShells.default = pkgs.mkShell {
          buildInputs = with pkgs; [
            flint3
            gmp
            mpfr
            gcc
            gnumake
            pkg-config
            gdb
            gnuplot
          ];

          shellHook = ''
            echo "FLINT development environment loaded"
          '';
        };
      }
    );
}
