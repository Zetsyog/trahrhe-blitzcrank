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

        # PolyLib (MIT), upstream git: not packaged in nixpkgs
        polylib = pkgs.stdenv.mkDerivation {
          pname = "polylib";
          version = "6.02-unstable-2026-12-14";
          src = pkgs.fetchFromGitHub {
            owner = "vincentloechner";
            repo = "polylib";
            rev = "c90e5c7b3c985b2cdd74f04cef8f5aea5ea71693";
            hash = "sha256-9Q60qzNj3qqc+vQasAjsG1TvTY6dFASZa9EFhyFo/Qs=";
          };
          nativeBuildInputs = [ pkgs.autoreconfHook pkgs.pkg-config ];
          buildInputs = [ pkgs.gmp ];
          enableParallelBuilding = true;
          doCheck = false;
        };

        buildDeps = [ barvinok pkgs.gmp pkgs.ntl ];
        nativeDeps = with pkgs; [ cmake pkg-config ];

        trahrhe = pkgs.stdenv.mkDerivation {
          pname = "trahrhe";
          version = pkgs.lib.fileContents ./VERSION;
          src = self;
          buildInputs = buildDeps;
          nativeBuildInputs = nativeDeps;
          # the test suite compiles and runs the generated headers
          doCheck = true;
          checkPhase = ''
            runHook preCheck
            ctest --output-on-failure -j $NIX_BUILD_CORES -E '^memcheck-'
            runHook postCheck
          '';
        };
        # Prototype without barvinok: the interpolation counter, plain isl
        # (MIT) and GMP only. The goldens are barvinok's output and the count
        # tests need barvinok: only the semantic tests run, on the domains the
        # prototype counts in reasonable time.
        trahrhe-interp = trahrhe.overrideAttrs (old: {
          pname = "trahrhe-interp";
          buildInputs = [ pkgs.isl_0_27 pkgs.gmp ];
          cmakeFlags = (old.cmakeFlags or [ ]) ++ [
            "-DTRAHRHE_COUNT_BACKEND=interp"
            "-DTRAHRHE_WITH_BARVINOK=OFF"
          ];
          checkPhase = ''
            runHook preCheck
            ctest --output-on-failure -j $NIX_BUILD_CORES \
              -LE 'memcheck|golden|count' -E "$TRAHRHE_INTERP_SLOW"
            runHook postCheck
          '';
          TRAHRHE_INTERP_SLOW = "(stencil4|skew3b|mod3)(-|$)";
        });
        # Prototype without barvinok: PolyLib's Ehrhart polynomials, with isl,
        # PolyLib (both MIT) and GMP only. Same tests as trahrhe-interp.
        trahrhe-polylib = trahrhe-interp.overrideAttrs (old: {
          pname = "trahrhe-polylib";
          buildInputs = [ pkgs.isl_0_27 polylib pkgs.gmp ];
          cmakeFlags = (trahrhe.cmakeFlags or [ ]) ++ [
            "-DTRAHRHE_COUNT_BACKEND=polylib"
            "-DTRAHRHE_WITH_BARVINOK=OFF"
          ];
        });
        # Release image (pushed by the release-docker CI job). It holds the
        # exact trahrhe store path that the checks test.
        #   docker run --rm -v "$PWD:/work" trahrhe:X.Y.Z -d "..." -g -o out.h
        dockerImage = pkgs.dockerTools.buildLayeredImage {
          name = "trahrhe";
          tag = trahrhe.version;
          contents = [ trahrhe pkgs.bashInteractive pkgs.coreutils ];
          # a writable /tmp for programs run in the image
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
          inherit barvinok polylib trahrhe trahrhe-interp trahrhe-polylib;
          default = trahrhe;
        }
        // pkgs.lib.optionalAttrs pkgs.stdenv.isLinux { inherit dockerImage; };

        checks = {
          # build + test suite
          default = trahrhe;
          # build without barvinok + semantic tests (prototype)
          interp = trahrhe-interp;
          polylib = trahrhe-polylib;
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
