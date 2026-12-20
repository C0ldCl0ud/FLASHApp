# Targeted acquisition backend

Bundled scientific backend synchronized from C0ldCl0ud/TDP_master_thesis
commit dfa2140f686a09c0d7d7052d5db821c4651b631a (native consensus migration, 113 local regression tests,
eight E. coli samples across four FAIMS CVs). No separate checkout required.

Requires numpy, scipy, matplotlib, pyopenms and compatible OpenMS tools
on PATH (or configured executable paths), including FLASHQuantConsensus
with -out_membership from t0mdavid-m/OpenMS PR #16 or a later compatible build.
Run using the bundled Windows CPython or a Linux/WSL development environment. Windows aliases use hard links with a copy fallback; Linux uses symbolic links.
Default MBR FDR 0.01; downstream statistics default to direct-only.
Native MBR and statistical MBR policy are independent settings.

The template stage runner is src/python-tools/targeted_stage.py.
Keep bundled scientific modules synchronized with the validated thesis revision.

The bundled subset uses the template stage runner exclusively; standalone workflow execution, plotting and filename-derived sample discovery are not included. Multi-run consensus requires native observation metadata, and inclusion ranking requires original direct feature quantities. Singleton selection remains supported. The thesis repository retains its independent CLI and research utilities.
