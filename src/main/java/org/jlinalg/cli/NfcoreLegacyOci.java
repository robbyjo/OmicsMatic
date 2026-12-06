/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import static org.jlinalg.cli.NextflowFiles.*;

/** Execute the exact legacy OCI image in a separately installed unprivileged user-space runtime. */
final class NfcoreLegacyOci {
    static final String BACKEND = "oci-userspace";
    static final String RESOURCES = "/org/jlinalg/omics/nfcore-epigenomics121-oci/";
    private static final int MAX_METADATA = 1048576;
    private final String pipeline;
    private final Path home, workspace;
    private final Pin runtimePin, launcherPin, verifierPin;
    private final Map<Path, String> supportFiles;
    private final NextflowProcess.Limits limits;

    static void validateBackend(Map<?, ?> request) throws IOException {
        if (!BACKEND.equals(text(request.get("execution_backend"))))
            throw new NextflowProcess.Unavailable("Unsupported execution backend for legacy nf-core 1.2.1. Select oci-userspace or an original Apptainer request. Analysis skipped.");
        checkHome(text(request.get("oci_home")));
    }

    private static void checkHome(String path) throws IOException {
        if (!path.matches("/[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)*")
                || java.util.Arrays.stream(path.split("/")).anyMatch(s -> s.equals(".") || s.equals("..")))
            throw new IOException("Use a normalized absolute Linux OCI installation path with plain ASCII names");
    }

    static String overlay(String home, int cpus, long memory) throws IOException {
        checkHome(home);
        if (cpus < 1 || cpus > 1024 || memory < 16777216 || memory > 1099511627776L)
            throw new IOException("Invalid explicit local executor capacities");
        return "process.executor = 'local'\nexecutor.cpus = " + cpus + "\nexecutor.memory = '" + memory
                + " B'\nprocess.shell = ['" + home + "/bin/exec', '/bin/bash', '-euo', 'pipefail']\n";
    }

    static void verifyOverlay(Map<?, ?> request, NfcoreEngineBundle.Verified engine) throws IOException {
        var recipe = object(json(engine.attempt().resolve("request.json"), 4194304));
        var workflow = object(recipe.get("workflow"));
        var tools = list(recipe.get("required_tools"));
        boolean optionalDot = NfcoreAtacseq121Request.PROFILE.equals(request.get("pipeline_profile")) && tools.size() == 2
                && "dot".equals(object(tools.get(1)).get("name"));
        if (!"main.nf".equals(workflow.get("entrypoint")) || !strings(workflow.get("profiles")).isEmpty()
                || !strings(workflow.get("configs")).equals(List.of("nextflow.config", "runtime/host.config"))
                || (tools.size() != 1 && !optionalDot))
            throw new IOException("Saved engine recipe differs from the original OCI backend selection");
        var launcher = object(tools.get(0));
        if (!"exec".equals(launcher.get("name")) || !(text(request.get("oci_home")) + "/bin/exec").equals(launcher.get("path")))
            throw new IOException("Saved engine recipe uses a different OCI launcher");
        var files = new NfcoreScientificFiles(engine);
        String expected = overlay(text(request.get("oci_home")), (int) integer(request.get("executor_cpus"), 1, 1024),
                integer(request.get("executor_memory_bytes"), 16777216, 1099511627776L));
        if (!utf8(bytes(files.inputMember(files.alias("workflow") + "/runtime/host.config"), MAX_METADATA)).equals(expected))
            throw new IOException("Saved runtime overlay differs from the requested OCI home or executor capacities");
    }

    static Map<String, String> environment() {
        return Map.of("PATH", "/usr/bin:/bin", "LANG", "C.UTF-8", "LC_ALL", "C.UTF-8", "TZ", "UTC");
    }

    NfcoreLegacyOci(String pipeline, Path home, Path workspace, NextflowProcess.Limits limits) throws IOException {
        if (!System.getProperty("os.name").equals("Linux") || !Set.of("amd64", "x86_64").contains(System.getProperty("os.arch")))
            throw new NextflowProcess.Unavailable("Original OCI execution needs Linux x86_64. Verify saved results on any supported host. Analysis skipped.");
        checkHome(home.toString());
        if (!Files.isDirectory(home) || !Files.isExecutable(home.resolve("bin/exec")) || !Files.isExecutable(home.resolve("bin/verify"))
                || !Files.isRegularFile(home.resolve("RUNTIME.json")))
            throw new NextflowProcess.Unavailable("Original user-space OCI runtime or launcher is unavailable. Prepare the exact runtime with the exported OCI setup and retry a new run. Analysis skipped.");
        this.home = directory(home);
        this.workspace = directory(workspace);
        if (workspace.startsWith(home) || home.startsWith(workspace)) throw new IOException("Runtime and analysis directories must be disjoint");
        this.pipeline = pipeline;
        this.limits = limits;
        runtimePin = pinResource(pipeline + "-runtime.json");
        launcherPin = pinResource("oci_exec.py");
        verifierPin = pinResource("prepare_oci.py");
        var manifest = object(SimpleJson.parse(utf8(resource(pipeline + "-runtime.json"))));
        if (!("nf-core/" + pipeline).equals(manifest.get("pipeline")) || !"1.2.1".equals(manifest.get("version"))
                || !launcherPin.sha256().equals(manifest.get("launcher_sha256")) || !verifierPin.sha256().equals(manifest.get("verifier_sha256")))
            throw new IOException("Packaged OCI source selection, launcher or verifier differs from its original runtime manifest");
        var paths = object(manifest.get("paths"));
        var support = object(manifest.get("support"));
        var guards = new java.util.LinkedHashMap<Path, String>();
        for (String name : List.of("proot", "talloc", "umoci"))
            guards.put(home.resolve(member(text(paths.get(name)))), text(support.get(name + "_sha256")));
        for (String name : List.of("guest_environment", "environment_export"))
            guards.put(home.resolve(member(text(paths.get(name)))), text(manifest.get(name + "_sha256")));
        var inventory = object(manifest.get("inventory"));
        guards.put(home.resolve(member(text(inventory.get("file")))), text(inventory.get("sha256")));
        var resolver = object(manifest.get("resolver"));
        Path hosts = home.resolve(member(text(resolver.get("path")))).resolve("hosts");
        guards.put(hosts, text(resolver.get("hosts_sha256")));
        supportFiles = Map.copyOf(guards);
        verify();
        Files.copy(home.resolve("RUNTIME.json"), workspace.resolve("RUNTIME.json"));
        if (!pin(workspace.resolve("RUNTIME.json"), MAX_METADATA, () -> { }).equals(runtimePin))
            throw new IOException("Runtime declaration changed during capture");
    }

    static void exportSetup(Path target) throws IOException {
        Path output = target.toAbsolutePath().normalize();
        if (output.getParent() == null || !output.getParent().toRealPath().equals(output.getParent()))
            throw new IOException("Use a new OCI setup directory with a canonical existing parent");
        byte[] preparer = resource("prepare_oci.py");
        byte[] launcher = resource("oci_exec.py");
        Files.createDirectory(output);
        Files.write(output.resolve("prepare_oci.py"), preparer, java.nio.file.StandardOpenOption.CREATE_NEW);
        Files.write(output.resolve("oci_exec.py"), launcher, java.nio.file.StandardOpenOption.CREATE_NEW);
    }

    private static Pin pinResource(String name) throws IOException {
        byte[] raw = resource(name);
        return new Pin(raw.length, sha(raw));
    }

    private static byte[] resource(String name) throws IOException {
        try (var stream = NfcoreLegacyOci.class.getResourceAsStream(RESOURCES + name)) {
            if (stream == null) throw new IOException("Missing packaged OCI qualification resource: " + name);
            byte[] bytes = stream.readNBytes(MAX_METADATA + 1);
            if (bytes.length > MAX_METADATA) throw new IOException("OCI qualification resource exceeds metadata capacity");
            return bytes;
        }
    }

    void verify() throws IOException {
        if (!pin(home.resolve("bin/exec"), MAX_METADATA, () -> { }).equals(launcherPin)
                || !pin(home.resolve("bin/verify"), MAX_METADATA, () -> { }).equals(verifierPin)
                || !pin(home.resolve("RUNTIME.json"), MAX_METADATA, () -> { }).equals(runtimePin))
            throw new IOException("Installed OCI launcher, verifier or pinned original image declaration changed");
        for (var entry : supportFiles.entrySet())
            if (!pin(entry.getKey(), 134217728, () -> { }).sha256().equals(entry.getValue()))
                throw new IOException("Original OCI runtime member changed: " + home.relativize(entry.getKey()));
    }

    void health() throws IOException {
        run(List.of(home.resolve("bin/verify").toString()), "inventory-before");
        run(List.of(home.resolve("bin/exec").toString(), "/bin/true"), "guest-health");
    }

    void finish() throws IOException {
        run(List.of(home.resolve("bin/verify").toString()), "inventory-after");
        verifySaved(workspace, pipeline, home.toString());
    }

    private void run(List<String> command, String stage) throws IOException {
        try {
            NfcoreProcess.executeSession(command, environment(), workspace.resolve(stage), workspace, workspace, limits, this::verify, () -> { });
        } catch (IOException failure) {
            Path log = workspace.resolve(stage).resolve("process.stderr");
            Path ledger = workspace.resolve(stage).resolve("process.json");
            if (Files.isRegularFile(log) && Files.isRegularFile(ledger)) {
                var status = object(json(ledger, 67108864));
                boolean retired = status.containsKey("exit_code") && integer(status.get("exit_code"), 0, 255) != 0
                        && list(status.get("owned_live_after_cleanup")).isEmpty() && !status.containsKey("cleanup_state")
                        && (!status.containsKey("suppressed") || list(status.get("suppressed")).isEmpty());
                String diagnostic = utf8(bytes(log, MAX_METADATA)).toLowerCase(java.util.Locale.ROOT);
                if (retired && integer(status.get("exit_code"), 0, 255) == 3 && diagnostic.contains("skip3"))
                    throw new NextflowProcess.Unavailable("The selected OCI runtime is unavailable on this host. See " + log + " and supply a permitted runtime. Analysis skipped.");
                if (retired && stage.equals("guest-health") && diagnostic.contains("ptrace") && (diagnostic.contains("operation not permitted") || diagnostic.contains("permission denied")))
                    throw new NextflowProcess.Unavailable("This host forbids tracing for the user-space OCI backend. Choose a permitted host or the qualified Apptainer installation. Analysis skipped. See " + log);
            }
            throw failure;
        }
    }

    static Pin verifySaved(Path workspace, String pipeline, String installedHome) throws IOException {
        checkHome(installedHome);
        if (!Set.of("chipseq", "atacseq").contains(pipeline)) throw new IOException("Unknown legacy OCI pipeline");
        Pin expected = pinResource(pipeline + "-runtime.json");
        if (!pin(workspace.resolve("RUNTIME.json"), MAX_METADATA, () -> { }).equals(expected))
            throw new IOException("Saved original OCI runtime differs from the qualified " + pipeline + " image");
        for (String stage : List.of("inventory-before", "guest-health", "inventory-after")) {
            var process = object(json(workspace.resolve(stage).resolve("process.json"), 67108864));
            var command = strings(process.get("command"));
            var required = stage.equals("guest-health") ? List.of(installedHome + "/bin/exec", "/bin/true")
                    : List.of(installedHome + "/bin/verify");
            if (command.size() < required.size() || !command.subList(command.size() - required.size(), command.size()).equals(required))
                throw new IOException("Saved OCI health command or runtime path differs: " + stage);
            if (!"completed-process-only".equals(process.get("status")) || integer(process.get("exit_code"), 0, 255) != 0
                    || !list(process.get("owned_live_after_cleanup")).isEmpty() || process.containsKey("error")
                    || process.containsKey("cleanup_state") || process.containsKey("suppressed") && !list(process.get("suppressed")).isEmpty())
                throw new IOException("Saved OCI prerequisite did not complete cleanly: " + stage);
            if (!stage.equals("guest-health")) {
                var manifest = object(SimpleJson.parse(utf8(resource(pipeline + "-runtime.json"))));
                var inventory = object(manifest.get("inventory"));
                var report = object(json(workspace.resolve(stage).resolve("process.stdout"), MAX_METADATA));
                if (!"PASS".equals(report.get("status")) || !manifest.get("pipeline").equals(report.get("pipeline"))
                        || integer(inventory.get("entries"), 1, 10000000) != integer(report.get("entries"), 1, 10000000)
                        || !inventory.get("sha256").equals(report.get("inventory_sha256")))
                    throw new IOException("Saved OCI inventory proof differs from the original image: " + stage);
            }
        }
        return expected;
    }
}
