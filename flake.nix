{
  description = "fits-aperture-photometry: aperture photometry on a real FITS image";

  inputs.nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";

  outputs = { self, nixpkgs }:
    let
      system = "x86_64-linux";
      pkgs = import nixpkgs { inherit system; };

      # The same scientific stack as requirements.txt, but built from nixpkgs
      # so the whole environment is reproducible from this lockfile alone.
      pythonEnv = pkgs.python312.withPackages (ps: with ps; [
        astropy
        photutils
        matplotlib
        numpy
        scipy
      ]);
    in
    {
      devShells.${system}.default = pkgs.mkShell {
        packages = [ pythonEnv ];
        shellHook = ''
          echo "fits-aperture-photometry dev shell (nix)"
          echo "python: $(python --version)"
          echo "run:    python aperture_photometry.py"
        '';
      };

      # `nix run` -> execute the analysis directly
      apps.${system}.default = {
        type = "app";
        program = "${pkgs.writeShellScript "run-photometry" ''
          exec ${pythonEnv}/bin/python ${self}/aperture_photometry.py
        ''}";
      };
    };
}
