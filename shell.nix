#for non-nix users
{ pkgs ? import <nixpkgs> { } }:

let
  pythonEnv = pkgs.python312.withPackages (ps: with ps; [
    astropy
    photutils
    matplotlib
    numpy
    scipy
  ]);
in
pkgs.mkShell {
  packages = [ pythonEnv ];
  shellHook = ''
    echo "run: python aperture_photometry.py"
  '';
}
