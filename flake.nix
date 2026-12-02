{
  description = "trahrhe-blitzcrank: inverted ranking Ehrhart polynomial calculator";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixpkgs-unstable";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs =
    { self, nixpkgs, flake-utils, ... }:
    flake-utils.lib.eachDefaultSystem (
      system:
      let
        pkgs = nixpkgs.legacyPackages.${system};

        # barvinok is not packaged in nixpkgs.
        barvinok = pkgs.stdenv.mkDerivation rec {
          pname = "barvinok";
          version = "0.41.8";
          src = pkgs.fetchurl {
            url = "https://barvinok.sourceforge.io/barvinok-${version}.tar.gz";
            sha256 = "sha256-zED+7lqILqn7ruaWswPzd+nEayMhgxMDSAvtGtuOyjo=";
          };
          buildInputs = [ pkgs.gmp pkgs.ntl ];
          nativeBuildInputs = [ pkgs.pkg-config ];
          configureFlags = [
            "--with-ntl-prefix=${pkgs.ntl}"
            "--with-gmp-prefix=${pkgs.gmp.dev}"
          ];
          enableParallelBuilding = true;
          doCheck = false;
        };

        buildDeps = [ barvinok pkgs.gmp pkgs.ntl ];
        nativeDeps = with pkgs; [ cmake pkg-config bison flex ];

        trahrhe = pkgs.stdenv.mkDerivation {
          pname = "trahrhe";
          version = pkgs.lib.fileContents ./VERSION;
          src = self;
          buildInputs = buildDeps;
          nativeBuildInputs = nativeDeps ++ [ pkgs.makeWrapper ];
          # `-n` shells out to maxima at runtime; maxima's launcher script
          # itself needs sed and coreutils (missing in the Docker image)
          postInstall = ''
            wrapProgram $out/bin/trahrhe --prefix PATH : ${
              pkgs.lib.makeBinPath [ pkgs.maxima pkgs.gnused pkgs.coreutils ]
            }
          '';
          # the test suite compiles generated headers and needs maxima
          doCheck = true;
          nativeCheckInputs = [ pkgs.maxima ];
          checkPhase = ''
            runHook preCheck
            ctest --output-on-failure -j $NIX_BUILD_CORES -E '^memcheck-'
            runHook postCheck
          '';
        };
        # Release image (pushed by the release-docker CI job). It holds the
        # exact trahrhe store path that the checks test; maxima comes with the
        # wrapper's closure (`-n`).
        #   docker run --rm -v "$PWD:/work" trahrhe:X.Y.Z -d "..." -g -o out.h
        dockerImage = pkgs.dockerTools.buildLayeredImage {
          name = "trahrhe";
          tag = trahrhe.version;
          contents = [ trahrhe pkgs.bashInteractive pkgs.coreutils ];
          # maxima writes temporary files
          extraCommands = ''
            mkdir -p work tmp
            chmod 1777 tmp
          '';
          config = {
            Entrypoint = [ "${trahrhe}/bin/trahrhe" ];
            WorkingDir = "/work";
            Env = [ "HOME=/tmp" "TMPDIR=/tmp" ];
            Labels = {
              "org.opencontainers.image.title" = "trahrhe";
              "org.opencontainers.image.version" = trahrhe.version;
              "org.opencontainers.image.licenses" = "MIT";
            };
          };
        };
      in
      {
        packages = {
          inherit barvinok trahrhe;
          default = trahrhe;
        }
        // pkgs.lib.optionalAttrs pkgs.stdenv.isLinux { inherit dockerImage; };

        checks = {
          # build + test suite
          default = trahrhe;
          # a separate project using the installed package (find_package)
          consumer = pkgs.stdenv.mkDerivation {
            pname = "trahrhe-consumer";
            version = trahrhe.version;
            src = ./test/package;
            nativeBuildInputs = [ pkgs.cmake pkgs.pkg-config ];
            buildInputs = [ trahrhe ] ++ buildDeps;
            installPhase = ''
              ./consumer | tee $out
            '';
          };
        };

        devShells.default = pkgs.mkShell {
          inputsFrom = [ trahrhe ];
          packages = with pkgs; [
            maxima
            valgrind
            gdb
            clang-tools # clang-format / clang-tidy / clangd
            cmake-format
            git-cliff # CHANGELOG.md and release notes (cliff.toml)
          ];
        };
      }
    );
}
