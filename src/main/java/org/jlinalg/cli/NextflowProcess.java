/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileVisitResult;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.SimpleFileVisitor;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.time.Instant;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Owned Linux workflow process primitive with captured staged-link containment.
 * FIFOs/sockets are observed as metadata only. A successful process still needs
 * the complete Nextflow task, input, output and bundle admission checks.
 */
final class NextflowProcess {
    private NextflowProcess() { }
    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }
    static final class UnexpectedExit extends IOException {
        private static final long serialVersionUID=1L;
        final int exitCode;
        final String work;
        UnexpectedExit(int exitCode,Path work){super("Original Nextflow process failed, exit "+exitCode);this.exitCode=exitCode;this.work=work.toString();}
    }
    @FunctionalInterface interface Check { void verify() throws IOException; }
    record Limits(long wallMillis, long addressSpaceBytes, long cpuSeconds, long fileBytes,
            int openFiles, long workspaceBytes, int fileCount, int processes, int threads,
            long sampledRssBytes, int monitorMillis) {
        Limits {
            if (wallMillis < 1 || wallMillis > 604800000L || addressSpaceBytes < 16777216 || addressSpaceBytes > 1099511627776L
                    || cpuSeconds < 1 || cpuSeconds > 604800 || fileBytes < 1 || fileBytes > 1000000000000L
                    || openFiles < 8 || openFiles > 1048576 || workspaceBytes < 1 || workspaceBytes > 1000000000000L
                    || fileCount < 4 || fileCount > 1000000 || processes < 1 || processes > 4096
                    || threads < 1 || threads > 1048576 || sampledRssBytes < 1 || sampledRssBytes > 1099511627776L
                    || monitorMillis < 1 || monitorMillis > 1000)
                throw new IllegalArgumentException("Invalid explicit Nextflow process capacities");
        }
        static Limits health() { return new Limits(60000, 1073741824, 60, 16777216, 256, 134217728, 256, 8, 64, 536870912, 25); }
    }
    record Identity(long pid, long startTicks, long parent, long group, long session, String state) { }
    record Result(Path work, Path stdout, Path stderr, Path ledger, int exitCode, long elapsedMillis,
            long peakWorkspaceBytes, long peakSampledRssBytes, int peakProcesses, int peakThreads,
            List<Identity> ownedProcesses, List<Long> ownedLiveAfterCleanup) {
        Result { ownedProcesses = List.copyOf(ownedProcesses); ownedLiveAfterCleanup = List.copyOf(ownedLiveAfterCleanup); }
    }

    /** Package-private seam for real controlled helper-process tests. */
    static Result executeOwned(List<String> command, Map<String, String> environment, Path newWork,
            Path allowedRoot, Limits limits, Check integrity, Runnable cancellation) throws IOException {
        return execute(command,environment,newWork,newWork,allowedRoot,newWork,limits,integrity,cancellation);
    }

    /** Stable engine cwd/cache across attempts; each attempt owns new diagnostics. */
    static Result executeSession(List<String> command, Map<String,String> environment,Path newRecord,
            Path workingDirectory,Path allowedRoot,Limits limits,Check integrity,Runnable cancellation)throws IOException {
        return executeSession(command,environment,newRecord,workingDirectory,allowedRoot,limits,integrity,cancellation,true);
    }

    /** Explicit-environment workflows retain the caller's HOME selection. */
    static Result executeSessionEnvironment(List<String> command, Map<String,String> environment,Path newRecord,
            Path workingDirectory,Path allowedRoot,Limits limits,Check integrity,Runnable cancellation)throws IOException {
        return executeSession(command,environment,newRecord,workingDirectory,allowedRoot,limits,integrity,cancellation,false);
    }

    /** Exact declared informational exit only; never the default analysis path. */
    static Result executeInformationalProbe(List<String> command,Map<String,String> environment,Path newRecord,
            Path workingDirectory,Path allowedRoot,Limits limits,Check integrity,Runnable cancellation,int expectedExit)throws IOException {
        if(expectedExit<1||expectedExit>125)throw new IOException("Require an explicit non-signal informational exit code");
        NextflowFiles.directory(workingDirectory);if(!workingDirectory.startsWith(allowedRoot))throw new IOException("Informational probe cwd escapes its owned root");
        return execute(command,environment,newRecord,workingDirectory,allowedRoot,allowedRoot,limits,integrity,cancellation,false,expectedExit);
    }

    private static Result executeSession(List<String> command, Map<String,String> environment,Path newRecord,
            Path workingDirectory,Path allowedRoot,Limits limits,Check integrity,Runnable cancellation,boolean ownedHome)throws IOException {
        NextflowFiles.directory(workingDirectory);
        if(!workingDirectory.startsWith(allowedRoot))throw new IOException("Nextflow session cwd escapes its owned root");
        return execute(command,environment,newRecord,workingDirectory,allowedRoot,allowedRoot,limits,integrity,cancellation,ownedHome);
    }

    private static Result execute(List<String> command,Map<String,String> environment,Path newWork,Path workingDirectory,
            Path allowedRoot,Path observedRoot,Limits limits,Check integrity,Runnable cancellation)throws IOException {
        return execute(command,environment,newWork,workingDirectory,allowedRoot,observedRoot,limits,integrity,cancellation,true);
    }

    private static Result execute(List<String> command,Map<String,String> environment,Path newWork,Path workingDirectory,
            Path allowedRoot,Path observedRoot,Limits limits,Check integrity,Runnable cancellation,boolean ownedHome)throws IOException {
        return execute(command,environment,newWork,workingDirectory,allowedRoot,observedRoot,limits,integrity,cancellation,ownedHome,0);
    }
    private static Result execute(List<String> command,Map<String,String> environment,Path newWork,Path workingDirectory,
            Path allowedRoot,Path observedRoot,Limits limits,Check integrity,Runnable cancellation,boolean ownedHome,int expectedExit)throws IOException {
        Objects.requireNonNull(limits, "limits"); Objects.requireNonNull(integrity, "integrity"); Objects.requireNonNull(cancellation, "cancellation");
        if (!System.getProperty("os.name").equals("Linux")) throw new Unavailable("Owned Nextflow execution requires Linux Java");
        Path work = newWork.toAbsolutePath().normalize();
        if (!allowedRoot.isAbsolute() || !allowedRoot.normalize().equals(allowedRoot)
                || !allowedRoot.toRealPath().equals(allowedRoot) || !work.startsWith(allowedRoot))
            throw new IOException("Require the canonical owned bundle root for staged-link containment");
        if (work.getParent() == null || !work.getParent().toRealPath().equals(work.getParent())) throw new IOException("Require canonical parent and new owned process directory");
        cancellation.run(); integrity.verify(); Files.createDirectory(work);
        var invocation = new ArrayList<>(List.of("/usr/bin/setsid", "/usr/bin/prlimit", "--as=" + limits.addressSpaceBytes,
                "--cpu=" + limits.cpuSeconds, "--fsize=" + limits.fileBytes, "--nofile=" + limits.openFiles, "--"));
        invocation.addAll(List.copyOf(command));
        Path stdout = work.resolve("process.stdout"), stderr = work.resolve("process.stderr"), ledger = work.resolve("process.json");
        var record = new LinkedHashMap<String, Object>(); record.put("status", "launching"); record.put("command", invocation); record.put("limits", limits);
        String completedStatus=expectedExit==0?"completed-process-only":"completed-informational-probe-only";
        if(expectedExit!=0)record.put("informational_expected_exit_code",expectedExit);
        record.put("working_directory",workingDirectory.toAbsolutePath().normalize().toString());
        record.put("workspace_root",observedRoot.toAbsolutePath().normalize().toString());
        record.put("scope", "Hard per-process AS/CPU/file/nofile limits; wall/workspace/process/thread and sampled aggregate RSS checks. Sampled RSS is not a hard aggregate RSS bound.");
        Process child = null; Guard guard = null; IOException failure = null; long started = System.nanoTime();
        try {
            guard = new Guard(work); // The hook exists before ProcessBuilder.start.
            var cwd=workingDirectory.toAbsolutePath().normalize();
            var builder = new ProcessBuilder(invocation).directory(cwd.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
            var env = builder.environment(); env.clear(); env.putAll(environment); if(ownedHome)env.put("HOME", cwd.toString()); env.put("TMPDIR", cwd.toString());
            child = guard.launch(builder); record.put("owned_launcher_pid", child.pid()); record.put("status", "running");
            write(work.resolve("launch.json"), record); guard.observe();
            for (;;) {
                cancellation.run(); guard.requireOpen(); guard.observe(); guard.enforce(limits);
                guard.workspace = Math.max(guard.workspace, workspace(observedRoot, limits, allowedRoot));
                if (TimeUnit.NANOSECONDS.toMillis(System.nanoTime() - started) > limits.wallMillis) throw new IOException("Nextflow wall-time capacity exceeded");
                if (child.waitFor(limits.monitorMillis, TimeUnit.MILLISECONDS)) break;
            }
            guard.observe(); guard.enforce(limits); guard.workspace = Math.max(guard.workspace, workspace(observedRoot, limits, allowedRoot));
            record.put("exit_code", child.exitValue());
            if (child.exitValue() != expectedExit) throw new UnexpectedExit(child.exitValue(),work);
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt(); failure = new IOException("Nextflow process interrupted; no result is admitted", interrupted);
        } catch (IOException invalid) { failure = invalid;
        } catch (RuntimeException cancelled) { failure = new IOException("Nextflow process cancelled or invalid; no result is admitted", cancelled);
        } finally {
            try {
                if (guard != null) guard.cleanup();
                if (child != null && !child.waitFor(5, TimeUnit.SECONDS)) throw new IOException("Owned Nextflow launcher remains alive after cleanup");
            } catch (IOException | InterruptedException cleanup) {
                if (cleanup instanceof InterruptedException) Thread.currentThread().interrupt();
                if (failure == null) failure = new IOException("Nextflow owned-process cleanup failed", cleanup); else failure.addSuppressed(cleanup);
            }
            try {
                // A successful exit alone never admits scientific results.
                integrity.verify(); cancellation.run();
                if (guard != null) guard.workspace = Math.max(guard.workspace, workspace(observedRoot, limits, allowedRoot));
            } catch (IOException | RuntimeException changed) {
                if (failure == null) failure = new IOException("Nextflow input/runtime/workspace integrity failed after execution", changed); else failure.addSuppressed(changed);
            }
            record.put("status", failure == null ? completedStatus : "FAIL2-retained-no-result");
            if (failure != null) record.put("error", failure.toString());
            record.put("elapsed_millis", TimeUnit.NANOSECONDS.toMillis(System.nanoTime() - started));
            if (guard != null) {
                record.put("owned_processes", guard.identities());
                try { record.put("owned_live_after_cleanup", guard.live()); }
                catch (IOException unknown) { if (failure == null) failure = unknown; else failure.addSuppressed(unknown); record.put("cleanup_state", "unknown-requires-review"); }
                record.put("peak_workspace_bytes", guard.workspace); record.put("peak_sampled_rss_bytes", guard.rss); record.put("peak_processes", guard.processes); record.put("peak_threads", guard.threads);
            }
            try {
                String provisional = NextflowJson.json(record) + "\n";
                long additionalBytes = provisional.getBytes(StandardCharsets.UTF_8).length + warning(failure).getBytes(StandardCharsets.UTF_8).length;
                workspace(observedRoot, limits, allowedRoot, additionalBytes, 2);
            } catch (IOException capacity) { if (failure == null) failure = capacity; else failure.addSuppressed(capacity); }
            record.put("status", failure == null ? completedStatus : "FAIL2-retained-no-result");
            if (failure != null) { record.put("error", failure.toString()); record.put("suppressed", java.util.Arrays.stream(failure.getSuppressed()).map(Throwable::toString).toList()); }
            // Failed diagnostics remain even if their small final records put a
            // failed workspace over capacity. Such a run cannot return success.
            try { write(ledger, record); }
            catch (IOException diagnostic) { if (failure == null) failure = diagnostic; else failure.addSuppressed(diagnostic); }
            try { Files.writeString(work.resolve("WARNINGS.md"), warning(failure), StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW); }
            catch (IOException diagnostic) { if (failure == null) failure = diagnostic; else failure.addSuppressed(diagnostic);
                System.err.println("NEXTFLOW FAIL2 DIAGNOSTIC WRITE FAILED: " + diagnostic + ". Required action: retain the owned process directory and inspect its logs before rerunning."); }
            if (guard != null) guard.close();
        }
        if (failure != null) throw failure;
        return new Result(work, stdout, stderr, ledger, Objects.requireNonNull(child).exitValue(),
                TimeUnit.NANOSECONDS.toMillis(System.nanoTime() - started), guard.workspace, guard.rss, guard.processes, guard.threads, guard.identities(), guard.live());
    }

    record Sample(Identity identity, long rssBytes, int threads) { }
    private static Identity processIdentity(long pid,String stat)throws IOException {
        int end=stat.lastIndexOf(')');if(end<1)throw new IOException("Malformed owned process identity");
        String[] fields=stat.substring(end+2).trim().split(" +");if(fields.length<20)throw new IOException("Incomplete owned process identity");
        return new Identity(pid,Long.parseLong(fields[19]),Long.parseLong(fields[1]),Long.parseLong(fields[2]),Long.parseLong(fields[3]),fields[0]);
    }
    /** Fence status metrics with start-time/state reads: exiting tasks may report no threads. */
    static Sample sampleSnapshots(long pid,String firstStat,String status,String lastStat)throws IOException {
        try {
            Identity before=processIdentity(pid,firstStat),after=processIdentity(pid,lastStat);
            if(before.startTicks!=after.startTicks)return null;
            if(terminal(after))return new Sample(after,0,0);
            long rss=0;int threads=0;
            for(String line:status.split("\n")) {
                if(line.startsWith("VmRSS:")){String[] fields=line.trim().split("\\s+");if(fields.length!=3||!fields[2].equals("kB"))throw new IOException("Unknown Linux RSS units");rss=Math.multiplyExact(Long.parseLong(fields[1]),1024);}
                if(line.startsWith("Threads:"))threads=Integer.parseInt(line.substring(8).trim());
            }
            if(threads<1||rss<0)throw new IOException("Invalid process thread/RSS metrics for live pid "+pid+" state "+after.state);
            return new Sample(after,rss,threads);
        }catch(NumberFormatException|ArithmeticException malformed){throw new IOException("Invalid process identity/metrics",malformed);}
    }
    private static Sample sample(long pid) throws IOException {
        return sample(pid,NextflowProcess::bounded);
    }
    @FunctionalInterface interface ProcReader { String read(Path path,int maximum)throws IOException; }
    static Sample sample(long pid,ProcReader records)throws IOException {
        Path root = Path.of("/proc", Long.toString(pid));
        Identity before=null;
        try {
            String first=records.read(root.resolve("stat"),65536);before=processIdentity(pid,first);
            if(terminal(before))return new Sample(before,0,0);
            String status=records.read(root.resolve("status"),65536),last=records.read(root.resolve("stat"),65536);
            return sampleSnapshots(pid,first,status,last);
        } catch (NoSuchFileException vanished) { return null; }
        catch (NumberFormatException | ArithmeticException malformed) { throw new IOException("Invalid process identity/metrics", malformed); }
        catch(IOException unavailable) {
            // Linux procfs may return ESRCH from an already-open status/stat
            // descriptor. Require independent terminal/disappeared/reused
            // identity evidence; never treat a live unreadable task as zero.
            try {
                Identity after=processIdentity(pid,records.read(root.resolve("stat"),65536));
                if(before!=null&&before.startTicks!=after.startTicks)return null;
                if(terminal(after))return new Sample(after,0,0);
            }catch(NoSuchFileException vanished){return null;}
            catch(IOException|NumberFormatException unreadable){
                if(ProcessHandle.of(pid).filter(ProcessHandle::isAlive).isEmpty())return null;
                unavailable.addSuppressed(unreadable);
            }
            throw new IOException("Cannot inspect live Linux process "+pid+"; resource metrics remain unavailable",unavailable);
        }
    }
    private static boolean terminal(Identity value) { return value.state.equals("Z") || value.state.equals("X"); }

    private static final class Guard implements AutoCloseable {
        private final Path work;
        private final Instant fence = Instant.now().minusSeconds(2);
        private final Map<Long, Identity> known = new HashMap<>();
        private final Thread hook;
        private final Object launchLock = new Object();
        private boolean launching, closing;
        private long workspace, rss; private int processes, threads;
        Guard(Path work) {
            this.work = work; hook = new Thread(this::shutdown, "eagle-owned-process-shutdown"); Runtime.getRuntime().addShutdownHook(hook);
        }
        Process launch(ProcessBuilder builder) throws IOException {
            synchronized (launchLock) { if (closing) throw new IOException("Nextflow JVM shutdown began before launch"); launching = true; }
            try {
                Process result = builder.start();
                synchronized (this) { Sample initial = sample(result.pid()); if (initial != null) known.put(initial.identity.pid, initial.identity); }
                return result;
            } finally { synchronized (launchLock) { launching = false; launchLock.notifyAll(); } }
        }
        void requireOpen() throws IOException { synchronized (launchLock) { if (closing) throw new IOException("Nextflow JVM shutdown began during execution"); } }
        synchronized void observe() throws IOException {
            var samples = new HashMap<Long, Sample>(); var active = new HashMap<Long, Identity>(); var sessions = new HashSet<Long>();
            try (var paths = Files.newDirectoryStream(Path.of("/proc"))) {
                int inspected = 0;
                for (Path path : paths) {
                    if (!path.getFileName().toString().matches("[0-9]+")) continue;
                    if (++inspected > 100000) throw new IOException("Linux process inventory exceeds supported inspection capacity");
                    long pid = Long.parseLong(path.getFileName().toString()); Sample value;
                    try { value = sample(pid); } catch (IOException unavailable) { if (known.containsKey(pid)) throw unavailable; continue; }
                    if (value == null) continue; samples.put(pid, value); Identity prior = known.get(pid);
                    if (prior != null && prior.startTicks == value.identity.startTicks) {
                        active.put(pid, value.identity);
                        if (value.identity.session != ProcessHandle.current().pid() && value.identity.session == value.identity.group
                                && (known.containsKey(value.identity.session) || value.identity.session == value.identity.pid)) sessions.add(value.identity.session);
                    }
                }
            }
            // The unique newly owned cwd covers the interval before start()
            // returns and ordinary orphan descendants after a short-lived parent.
            for (var entry : samples.entrySet()) {
                long pid = entry.getKey();
                if (known.containsKey(pid) && known.get(pid).startTicks == entry.getValue().identity.startTicks) continue;
                try {
                    var handle = ProcessHandle.of(pid);
                    if (handle.isPresent() && handle.get().info().startInstant().filter(start -> !start.isBefore(fence)).isPresent()
                            && Path.of("/proc", Long.toString(pid), "cwd").toRealPath().equals(work)) active.put(pid, entry.getValue().identity);
                } catch (IOException vanishedOrForeign) { /* Unowned/inaccessible cwd never authorizes a kill. */ }
            }
            boolean changed;
            do {
                changed = false;
                for (Sample value : samples.values()) {
                    Identity id = value.identity;
                    if (active.containsKey(id.pid)) {
                        if (id.session == id.pid && id.group == id.pid) sessions.add(id.session);
                        continue;
                    }
                    Identity parent = active.get(id.parent);
                    if ((parent != null && id.startTicks >= parent.startTicks) || sessions.contains(id.session)) {
                        active.put(id.pid, id); changed = true;
                    }
                }
            } while (changed);
            for (Identity identity : active.values()) known.put(identity.pid, identity);
        }
        synchronized void enforce(Limits limits) throws IOException {
            long observedRss = 0; int observedThreads = 0, observedProcesses = 0;
            for (Identity identity : known.values()) {
                Sample current = sample(identity.pid);
                if (current == null || current.identity.startTicks != identity.startTicks || terminal(current.identity)) continue;
                observedRss = Math.addExact(observedRss, current.rssBytes); observedThreads = Math.addExact(observedThreads, current.threads); observedProcesses++;
            }
            rss = Math.max(rss, observedRss); threads = Math.max(threads, observedThreads); processes = Math.max(processes, observedProcesses);
            if (observedRss > limits.sampledRssBytes || observedThreads > limits.threads || observedProcesses > limits.processes)
                throw new IOException("Nextflow sampled RSS/thread/process capacity exceeded");
        }
        synchronized List<Identity> identities() { return known.values().stream().sorted(java.util.Comparator.comparingLong(Identity::pid)).toList(); }
        synchronized List<Long> live() throws IOException {
            var live = new ArrayList<Long>();
            for (Identity identity : known.values()) {
                Sample current = sample(identity.pid);
                if (current != null && current.identity.startTicks == identity.startTicks && !terminal(current.identity)) live.add(identity.pid);
            }
            return List.copyOf(live);
        }
        synchronized void cleanup() throws IOException {
            boolean wasInterrupted = Thread.interrupted();
            try {
                long deadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(5);
                do {
                    observe();
                    for (Identity identity : known.values()) {
                        var candidate = ProcessHandle.of(identity.pid);
                        Sample current = sample(identity.pid);
                        if (current != null && current.identity.startTicks == identity.startTicks && !terminal(current.identity))
                            candidate.ifPresent(ProcessHandle::destroyForcibly);
                    }
                    if (live().isEmpty()) return;
                    try { Thread.sleep(10); } catch (InterruptedException interrupted) { wasInterrupted = true; }
                } while (System.nanoTime() < deadline);
                throw new IOException("Owned Nextflow processes remain alive: " + live());
            } finally { if (wasInterrupted) Thread.currentThread().interrupt(); }
        }
        private void shutdown() {
            var record = new LinkedHashMap<String, Object>(); record.put("status", "shutdown-cleanup-started");
            try {
                synchronized (launchLock) {
                    closing = true; long deadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(10);
                    while (launching && System.nanoTime() < deadline) launchLock.wait(20);
                    if (launching) throw new IOException("Owned launch did not return during shutdown; inspect retained process state before rerunning");
                }
                cleanup(); record.put("status", "shutdown-owned-processes-terminal"); record.put("owned_processes", identities()); record.put("owned_live_after_cleanup", live());
            } catch (IOException | InterruptedException failure) { record.put("status", "shutdown-cleanup-failed"); record.put("error", failure.toString()); }
            record.put("required_action", "Interrupted workflow is incomplete. Keep this provisional directory and logs; inspect any recorded live process and rerun to a new output. Never admit interrupted results.");
            try {
                write(work.resolve("shutdown.json"), record);
                Files.writeString(work.resolve("SHUTDOWN_WARNINGS.md"), "# Nextflow FAIL2 interrupted workflow\n\n"
                        + record.get("status") + "\n\nRequired action: keep the provisional directory, shutdown ledger and logs. Inspect any recorded nonterminal owned process before rerunning to a NEW output. Never admit interrupted results.\n",
                        StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
            }
            catch (IOException failure) { System.err.println("NEXTFLOW SHUTDOWN CLEANUP DIAGNOSTIC FAILED: " + failure + ". Required action: inspect retained process state before rerunning."); }
        }
        @Override public void close() { try { Runtime.getRuntime().removeShutdownHook(hook); } catch (IllegalStateException shuttingDown) { /* The hook owns final cleanup. */ } }
    }

    private static long workspace(Path root, Limits limits, Path allowedRoot) throws IOException {
        return workspace(root, limits, allowedRoot, 0, 0);
    }
    static void checkCapacity(Path root,Limits limits,long additionalBytes,int additionalFiles)throws IOException {
        workspace(root,limits,root,additionalBytes,additionalFiles);
    }
    private static long workspace(Path root, Limits limits, Path allowedRoot, long additionalBytes, int additionalFiles) throws IOException {
        long[] bytes = {0}; int[] count = {0};
        Files.walkFileTree(root, new SimpleFileVisitor<>() {
            @Override public FileVisitResult preVisitDirectory(Path path, BasicFileAttributes attrs) throws IOException {
                if (++count[0] > limits.fileCount || Files.isSymbolicLink(path)) throw new IOException("Owned Nextflow workspace file-count/link capacity exceeded"); return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path, BasicFileAttributes attrs) throws IOException {
                if (++count[0] > limits.fileCount) throw new IOException("Owned Nextflow file capacity exceeded");
                if (attrs.isSymbolicLink()) {
                    try {
                        Path target = Files.readSymbolicLink(path);
                        if (!path.getParent().resolve(target).normalize().startsWith(allowedRoot))
                            throw new IOException("Nextflow staged link escapes its captured bundle: " + path);
                        try {
                            if (!path.toRealPath().startsWith(allowedRoot))
                                throw new IOException("Nextflow staged link resolves outside its captured bundle: " + path);
                        } catch (NoSuchFileException notYetPresent) { /* A staged target may still be produced. */ }
                        bytes[0] = Math.addExact(bytes[0], target.toString().getBytes(StandardCharsets.UTF_8).length);
                    } catch (NoSuchFileException disappeared) { return FileVisitResult.CONTINUE; }
                } else if (attrs.isRegularFile()) {
                    bytes[0] = Math.addExact(bytes[0], attrs.size());
                } else {
                    // Real workflows may use transient FIFOs or local sockets.
                    // Never open/follow them during capacity observation. Their
                    // presence does not admit them as captured result files.
                    try {
                        int kind = ((Number)Files.getAttribute(path, "unix:mode", LinkOption.NOFOLLOW_LINKS)).intValue() & 0170000;
                        if (kind != 0010000 && kind != 0140000) throw new IOException("Unexpected Nextflow workspace special file: " + path);
                    } catch (NoSuchFileException disappeared) { return FileVisitResult.CONTINUE; }
                }
                if (bytes[0] > limits.workspaceBytes) throw new IOException("Owned Nextflow workspace byte capacity exceeded"); return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFileFailed(Path path, IOException failure) throws IOException {
                if (failure instanceof NoSuchFileException) return FileVisitResult.CONTINUE; throw failure;
            }
        });
        if (Math.addExact(bytes[0], additionalBytes) > limits.workspaceBytes || Math.addExact(count[0], additionalFiles) > limits.fileCount)
            throw new IOException("Owned Nextflow workspace capacity including final diagnostics exceeded");
        return bytes[0];
    }
    private static String warning(IOException failure) {
        return "# Nextflow process " + (failure == null ? "requires complete scientific output audit" : "FAIL2 failed")
                + "\n\n" + (failure == null ? "Process execution completed. Its exit code does not admit a scientific result; complete the prepared input/output audit." : failure.toString())
                + "\n\nRequired action: preserve this directory, stdout, stderr and process ledger. Admit results only after the complete scientific output audit. Correct any failure and rerun to a new output directory.\n";
    }
    private static String bounded(Path path, int maximum) throws IOException {
        try (var input = Files.newInputStream(path)) {
            byte[] data = input.readNBytes(maximum + 1); if (data.length > maximum) throw new IOException("Oversized Linux process record"); return new String(data, StandardCharsets.US_ASCII);
        }
    }
    private static void write(Path path, Object value) throws IOException {
        Files.writeString(path, NextflowJson.json(value) + "\n", StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
    }
}
