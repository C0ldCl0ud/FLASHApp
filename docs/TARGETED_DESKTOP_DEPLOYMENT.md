# Targeted acquisition desktop deployment

Use the existing Electron/NSIS installer and bundled CPython. Ordinary desktop
builds retain their existing OpenMS source and platform matrix. A Windows-only
validation installer is available by manually dispatching Build desktop app
with both targeted_runtime_run and targeted_simulator_run set to
owner/repository@successful-run-id. The native run must publish
openms-phase-containers-windows-x64 (bin/, share/OpenMS/, source-parent-commit.txt,
openms-commit.txt and SHA256SUMS.txt). The simulator run must publish
flashida-simulator-managed-exe (Flash.Simulator.exe). The artifact names are
the current build contract; no particular repository or revision is required.

The workflow checks successful run conclusions and records their actual head
commits. The native artifact build revision must agree with the selected run;
the native checksum inventory must cover every binary and shared-data file.
Use the optional repository secret TARGETED_ARTIFACT_READ_TOKEN if the default
GitHub token cannot read the selected repositories' Actions artifacts. Grant
only the necessary read access. Select trusted, mutually compatible builds:
successful CI and checksums are not proof of scientific or ABI compatibility.

The installer contains a single OpenMS runtime and a managed simulator beside
its DLLs. It does not distribute the physical instrument Flash.exe or vendor
interfaces. The simulator requires .NET Framework 4.8, distinct from the modern
.NET runtime used by the RAW reader. The installed payload is checked for its
recorded file inventory and hashes, TOPP capabilities and simulator runtime
diagnostics. A clean Windows installation and real replay still require testing.
The manual validation build does not publish releases.
