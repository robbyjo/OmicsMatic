/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.CRC32;
import org.apache.commons.compress.archivers.zip.ZipFile;
import static org.jlinalg.cli.NextflowFiles.*;

/** Independent original payload admission. Captured hashes do not authenticate a
 * producer or seal the host interpreter's standard library, loader or libraries.
 * No setup, download, import or scientific analysis is performed by this reader.
 */
final class WhatsHapRuntime {
    private WhatsHapRuntime() { }
    static final String RESOURCE = "/org/jlinalg/omics/whatshap/";
    static final String PROFILE = "WHATSHAP_ORIGINAL_LINUX_PY311_V1";
    static final String SITE = "lib/python3.11/site-packages/";
    private static final int METADATA_BYTES = 8388608;

    record Limits(int entries, long treeBytes, long fileBytes, long wheelDecodedBytes) {
        Limits {
            if (entries < 1 || entries > 100000 || treeBytes < 1 || fileBytes < 1
                    || fileBytes > treeBytes || wheelDecodedBytes < 1)
                throw new IllegalArgumentException("Invalid complete WhatsHap runtime capacities");
        }
        static Limits defaults() { return new Limits(20000, 2147483648L, 1073741824L, 1073741824L); }
    }
    record WheelPayload(Map<String, Pin> files, Set<String> directories,
            Set<String> distributions, long regularFiles) {
        WheelPayload { files = Map.copyOf(files); directories = Set.copyOf(directories); distributions = Set.copyOf(distributions); }
    }
    record Bound(Path binding, Path root, Path python, Path hostPython, String edition,
            Path sitePackages, Path source, Map<Path, Identity> fixedFiles,
            Map<Path, Path> hostAliases, Map<String, Entry> venvTree,
            Map<String, Entry> sourceTree, Limits limits) {
        Bound {
            fixedFiles = Map.copyOf(fixedFiles); hostAliases = Map.copyOf(hostAliases);
            venvTree = Map.copyOf(venvTree); sourceTree = Map.copyOf(sourceTree);
        }
        void verify(Runnable check) throws IOException {
            directory(root);
            if (mode(root) != 0700) throw new IOException("WhatsHap private runtime root mode changed");
            for (var alias : hostAliases.entrySet())
                if (!alias.getKey().toRealPath().equals(alias.getValue()) || !Files.isExecutable(alias.getKey()))
                    throw new IOException("WhatsHap host executable alias or permission changed");
            for (var file : fixedFiles.entrySet())
                if (!identity(file.getKey(), limits.fileBytes, check).equals(file.getValue()))
                    throw new IOException("WhatsHap runtime metadata/archive/host identity changed: " + file.getKey());
            if (!snapshot(root.resolve("venv"), limits, check).equals(venvTree)
                    || !snapshot(source, limits, check).equals(sourceTree))
                throw new IOException("Complete WhatsHap installed runtime or original source tree changed");
        }
        List<String> command(String... arguments) {
            // Resolving this alias to hostPython would silently lose the venv.
            var command = new ArrayList<>(List.of(python.toString(), "-I", "-B", "-m", "whatshap"));
            command.addAll(List.of(arguments)); return List.copyOf(command);
        }
        Map<String, String> environment(Path output) {
            var environment = new TreeMap<String, String>();
            environment.putAll(Map.of("PATH", "/usr/bin:/bin", "HOME", output.resolve("home").toString(),
                    "TMPDIR", output.resolve("workspace").toString(), "LANG", "C.UTF-8", "LC_ALL", "C.UTF-8",
                    "TZ", "UTC", "PYTHONNOUSERSITE", "1", "PYTHONDONTWRITEBYTECODE", "1"));
            environment.putAll(Map.of("OPENBLAS_NUM_THREADS", "1", "OMP_NUM_THREADS", "1", "MKL_NUM_THREADS", "1",
                    "REF_PATH", output.resolve("no-remote-reference").toString(),
                    "REF_CACHE", output.resolve("no-reference-cache").toString()));
            return Map.copyOf(environment);
        }
    }
    static byte[] asset(String name) throws IOException {
        try (var input = WhatsHapRuntime.class.getResourceAsStream(RESOURCE + name)) {
            if (input == null) throw new IOException("Missing packaged original WhatsHap asset: " + name);
            return input.readAllBytes();
        }
    }
    static void requireLinux() throws IOException {
        if (!System.getProperty("os.name").equals("Linux")
                || !Set.of("amd64", "x86_64").contains(System.getProperty("os.arch")))
            throw new NextflowProcess.Unavailable("WhatsHap requires permitted Linux x86_64 Java and exact separate CPython3.11.11 setup. Keep local WSL disabled; skip dependent analysis on this host.");
    }
    static Bound open(Path binding, String edition, Limits limits, Runnable check) throws IOException {
        requireLinux();
        if (!Set.of("2.3", "2.4").contains(edition))
            throw new NextflowProcess.Unavailable("Only explicit original WhatsHap2.3 and2.4 profiles are qualified; no version substitution");
        try { return openCompleted(binding, edition, limits, check); }
        catch (NoSuchFileException | AccessDeniedException missing) {
            throw new NextflowProcess.Unavailable("WhatsHap prerequisite missing or forbidden; skip dependent analysis and run permitted separate setup in a NEW path: " + missing);
        }
    }
    private static Object read(Path path) throws IOException {
        return NextflowParameters.parse(utf8(bytes(path, METADATA_BYTES)), METADATA_BYTES, 500000);
    }
    private static Path declared(Object value) throws IOException {
        Path path;
        try { path = Path.of(text(value)); } catch (InvalidPathException bad) { throw new IOException("Invalid literal WhatsHap path", bad); }
        if (!path.isAbsolute() || !path.normalize().equals(path)) throw new IOException("Require an absolute normalized WhatsHap path");
        return path;
    }
    private static void expectedPath(Object value, Path expected) throws IOException {
        if (!declared(value).equals(expected)) throw new IOException("WhatsHap declared layout differs from complete selected setup");
    }
    private static void falseValue(Object value) throws IOException {
        if (!Boolean.FALSE.equals(value)) throw new IOException("Prerequisite binding must not claim prior scientific analysis");
    }
    private static Identity capture(Path path, Pin expected, Map<Path, Identity> captured,
            Limits limits, Runnable check) throws IOException {
        Identity value = identity(path, limits.fileBytes, check);
        if (expected != null && !value.pin().equals(expected)) throw new IOException("WhatsHap complete independent file identity differs: " + path);
        captured.put(path, value); return value;
    }
    private static Bound openCompleted(Path binding, String edition, Limits limits, Runnable check) throws IOException {
        var files = new LinkedHashMap<Path, Identity>();
        Identity bindingIdentity = capture(binding, null, files, limits, check);
        Path root = directory(binding.getParent());
        if (!binding.getFileName().toString().equals("runtime-binding.json") || mode(root) != 0700)
            throw new IOException("Require exact completed private WhatsHap runtime binding and0700 root");
        Path completePath = root.resolve("COMPLETED.json");
        if (!Files.isRegularFile(completePath, LinkOption.NOFOLLOW_LINKS))
            throw new NextflowProcess.Unavailable("WhatsHap setup is incomplete. Supply successful permitted separate setup; dependent analysis is skipped");
        capture(completePath, null, files, limits, check);
        var complete = object(read(completePath));
        if (!text(complete.get("status")).equals("ORIGINAL_WHATSHAP_PREREQUISITES_READY")
                || !fingerprint(complete.get("binding_pin"), METADATA_BYTES).equals(bindingIdentity.pin()))
            throw new IOException("WhatsHap binding is not the exact completed setup");
        falseValue(complete.get("analysis_performed")); integer(complete.get("catalog_credit"), 0, 0);
        integer(complete.get("setup_commands"), 5, 5);
        var d = object(read(binding));
        keys(d, "schema_version", "profile", "edition", "python_version", "root", "python", "host_python",
                "site_packages", "source", "profiles_pin", "installer_pin", "inventory_pin", "wheel_payloads_pin",
                "archives", "full_source_archive", "host_executables", "analysis_performed");
        integer(d.get("schema_version"), 1, 1); falseValue(d.get("analysis_performed"));
        if (!PROFILE.equals(text(d.get("profile"))) || !edition.equals(text(d.get("edition"))))
            throw new NextflowProcess.Unavailable("Exact WhatsHap edition/profile differs; select matching permitted setup without changing scientific versions");
        if (!"3.11.11".equals(text(d.get("python_version")))) throw new NextflowProcess.Unavailable("Exact CPython3.11.11 setup is required");
        for (var item : Map.of("profiles_pin", "PROFILES.json", "installer_pin", "prepare_runtime.py").entrySet()) {
            byte[] original = asset(item.getValue());
            if (!fingerprint(d.get(item.getKey()), METADATA_BYTES).equals(new Pin(original.length, sha(original))))
                throw new NextflowProcess.Unavailable("WhatsHap setup assets differ from the selected JAR; export its setup and prepare a NEW runtime. Never refresh old bindings");
        }
        expectedPath(d.get("root"), root);
        Path venv = root.resolve("venv"), site = venv.resolve(SITE), source = root.resolve("source");
        Path python = venv.resolve("bin/python"), host = declared(d.get("host_python"));
        expectedPath(d.get("python"), python); expectedPath(d.get("site_packages"), site); expectedPath(d.get("source"), source);
        var aliases = new LinkedHashMap<Path, Path>();
        if (!host.toRealPath().equals(host) || !host.getFileName().toString().equals("python3.11"))
            throw new IOException("Require canonical declared original host Python3.11 executable");
        var executablePins = object(d.get("host_executables")); var expectedExecutables = new HashSet<String>();
        for (Path alias : List.of(host, Path.of("/usr/bin/setsid"), Path.of("/usr/bin/prlimit"))) {
            Path real = alias.toRealPath(); expectedExecutables.add(real.toString()); aliases.put(alias, real);
            if (!Files.isExecutable(alias)) throw new NextflowProcess.Unavailable("Required WhatsHap host executable forbidden: " + alias);
            capture(real, fingerprint(executablePins.get(real.toString()), limits.fileBytes), files, limits, check);
        }
        if (!executablePins.keySet().equals(expectedExecutables)) throw new IOException("WhatsHap host executable population differs");
        Path inventory = root.resolve("INSTALLED-INVENTORY.json"), wheelWitness = root.resolve("WHEEL-PAYLOADS.json");
        capture(inventory, fingerprint(d.get("inventory_pin"), METADATA_BYTES), files, limits, check);
        capture(wheelWitness, fingerprint(d.get("wheel_payloads_pin"), METADATA_BYTES), files, limits, check);
        var trees = object(read(inventory)); keys(trees, "venv", "source");
        var expectedVenv = installedEntries(trees.get("venv"), limits);
        var expectedSource = installedEntries(trees.get("source"), limits);
        if (!snapshot(venv, limits, check).equals(expectedVenv) || !snapshot(source, limits, check).equals(expectedSource))
            throw new IOException("Whole original WhatsHap captured inventory differs");
        var profiles = object(SimpleJson.parse(utf8(asset("PROFILES.json"))));
        var selected = object(object(profiles.get("editions")).get(edition));
        var allWheels = object(profiles.get("wheels")); var names = new HashSet<>(strings(profiles.get("common_wheels")));
        if (!names.add(text(selected.get("wheel")))) throw new IOException("Repeated original WhatsHap selection");
        var declarations = object(d.get("archives"));
        if (!declarations.keySet().equals(names)) throw new IOException("Complete selected WhatsHap wheel population differs");
        var witnessed = new TreeMap<String, Pin>(); var directories = new HashSet<String>(); var distributions = new HashSet<String>();
        for (String name : new TreeSet<>(names)) {
            check.run(); var spec = object(allWheels.get(name)); var declaration = object(declarations.get(name)); keys(declaration, "path", "pin");
            Path archive = root.resolve("archives").resolve(member(text(spec.get("filename"))));
            expectedPath(declaration.get("path"), archive); Pin wanted = fingerprint(spec, limits.fileBytes);
            if (!fingerprint(declaration.get("pin"), limits.fileBytes).equals(wanted)) throw new IOException("Runtime declaration attempts to replace an original wheel");
            capture(archive, wanted, files, limits, check);
            var payload = verifyWheel(archive, site, limits, check);
            if (payload.regularFiles != integer(spec.get("payload_files"), 1, limits.entries)) throw new IOException("Whole original wheel member population differs");
            for (var file : payload.files.entrySet()) if (witnessed.put(file.getKey(), file.getValue()) != null) throw new IOException("Overlapping complete original wheel payloads");
            directories.addAll(payload.directories); distributions.addAll(payload.distributions);
        }
        if (!parsePins(read(wheelWitness), limits).equals(witnessed)) throw new IOException("Captured wheel witness differs from independent original archives");
        verifyVenvLayout(venv, host, expectedVenv, witnessed.keySet(), directories, distributions);
        var sourceSpec = object(selected.get("full_source")); var original = object(d.get("full_source_archive")); keys(original, "path", "pin");
        Path archive = root.resolve("archives").resolve(member(text(sourceSpec.get("filename")))); expectedPath(original.get("path"), archive);
        Pin originalPin = fingerprint(sourceSpec, limits.fileBytes);
        if (!fingerprint(original.get("pin"), limits.fileBytes).equals(originalPin)) throw new IOException("Original release archive declaration differs");
        capture(archive, originalPin, files, limits, check);
        verifySource(expectedSource, object(sourceSpec.get("payload")), limits);
        integer(complete.get("whole_original_source_files"), integer(sourceSpec.get("files"), 1, limits.entries), integer(sourceSpec.get("files"), 1, limits.entries));
        integer(complete.get("whole_original_wheel_payload_files"), witnessed.size(), witnessed.size());
        var bound = new Bound(binding, root, python, host, edition, site, source, files, aliases, expectedVenv, expectedSource, limits);
        bound.verify(check); return bound;
    }
    static Map<String, Pin> parsePins(Object value, Limits limits) throws IOException {
        var result = new TreeMap<String, Pin>(); var rows = object(value);
        if (rows.size() > limits.entries) throw new IOException("Complete WhatsHap witness capacity exceeded");
        for (var row : rows.entrySet()) result.put(member(text(row.getKey())), fingerprint(row.getValue(), limits.fileBytes));
        return Map.copyOf(result);
    }
    static boolean rewrittenRecord(String name) {
        return name.indexOf('/') == name.lastIndexOf('/') && name.endsWith(".dist-info/RECORD");
    }
    private static void parents(String name, Set<String> directories) {
        for (int slash = name.lastIndexOf('/'); slash > 0; slash = name.lastIndexOf('/', slash - 1)) directories.add(name.substring(0, slash));
    }
    /** The archive must first be checked against its independent packaged pin.
     * Every original regular member is read to EOF and CRC-checked, including
     * vendored RECORD files. This method never extracts or rewrites a payload.
     */
    static WheelPayload verifyWheel(Path archive, Path site, Limits limits, Runnable check) throws IOException {
        directory(site);
        var files = new TreeMap<String, Pin>(); var directories = new HashSet<String>();
        var distributions = new HashSet<String>(); var seen = new HashSet<String>(); long decoded = 0, count = 0;
        try (var zip = ZipFile.builder().setPath(archive).get()) {
            var entries = zip.getEntries();
            while (entries.hasMoreElements()) {
                check.run(); var entry = entries.nextElement();
                String name = member(entry.isDirectory() ? entry.getName().replaceFirst("/$", "") : entry.getName());
                if (!seen.add(name) || seen.size() > limits.entries) throw new IOException("Repeated or excessive original wheel member population");
                int kind = entry.getUnixMode() & 0170000;
                if (entry.isUnixSymlink() || (entry.getUnixMode() & 07000) != 0
                        || kind != 0 && kind != (entry.isDirectory() ? 0040000 : 0100000))
                    throw new IOException("Unqualified original wheel link/privileged/nonregular mode");
                parents(name, directories);
                if (entry.isDirectory()) { directories.add(name); continue; }
                if (name.contains(".data/")) throw new IOException("Unqualified original wheel installation layout");
                count++; MessageDigest hash;
                try { hash = MessageDigest.getInstance("SHA-256"); } catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
                var crc = new CRC32(); long size = 0;
                try (InputStream stream = zip.getInputStream(entry)) {
                    byte[] buffer = new byte[65536];
                    for (int n; (n = stream.read(buffer)) >= 0;) {
                        check.run(); size = Math.addExact(size, n); decoded = Math.addExact(decoded, n);
                        if (size > limits.fileBytes || decoded > limits.wheelDecodedBytes) throw new IOException("Complete decoded original wheel capacity exceeded");
                        hash.update(buffer, 0, n); crc.update(buffer, 0, n);
                    }
                }
                if (size != entry.getSize() || crc.getValue() != entry.getCrc()) throw new IOException("Original complete wheel member size/CRC differs");
                if (rewrittenRecord(name)) { distributions.add(name.substring(0, name.indexOf('/'))); continue; }
                Pin expected = new Pin(size, HexFormat.of().formatHex(hash.digest())); Path installed = site.resolve(name);
                if (!installed.normalize().startsWith(site)) throw new IOException("Original wheel member escapes its site-packages root");
                if (!pin(installed, limits.fileBytes, check).equals(expected)) throw new IOException("Installed original wheel payload differs independently: " + name);
                int installedMode = mode(installed), expectedMode = (entry.getUnixMode() & 0111) == 0 ? 0644 : 0755;
                if (installedMode != -1 && installedMode != expectedMode) throw new IOException("Installed original wheel payload mode differs: " + name);
                files.put(name, expected);
            }
        }
        return new WheelPayload(files, directories, distributions, count);
    }
    static Map<String, Entry> installedEntries(Object value, Limits limits) throws IOException {
        var result = new TreeMap<String, Entry>(); var rows = object(value); long bytes = 0;
        if (rows.size() > limits.entries) throw new IOException("Complete installed WhatsHap entry capacity exceeded");
        for (var item : rows.entrySet()) {
            String name = member(text(item.getKey())); var row = object(item.getValue()); String kind = text(row.get("kind")); int mode = (int)integer(row.get("mode"), 0, 0777);
            Pin pin = null; String target = null;
            if (kind.equals("file")) { keys(row, "kind", "mode", "pin"); pin = fingerprint(row.get("pin"), limits.fileBytes); bytes = Math.addExact(bytes, pin.bytes()); }
            else if (kind.equals("directory")) keys(row, "kind", "mode");
            else if (kind.equals("symlink")) { keys(row, "kind", "mode", "target"); target = text(row.get("target")); }
            else throw new IOException("Nonregular installed WhatsHap entry");
            if (bytes > limits.treeBytes) throw new IOException("Complete installed WhatsHap byte capacity exceeded");
            result.put(name, new Entry(kind, pin, mode, target));
        }
        return Map.copyOf(result);
    }
    static Map<String, Entry> snapshot(Path root, Limits limits, Runnable check) throws IOException {
        directory(root); var result = new TreeMap<String, Entry>(); long[] bytes = {0};
        Files.walkFileTree(root, new SimpleFileVisitor<>() {
            private void add(Path path, Entry entry) throws IOException {
                check.run(); if (result.size() == limits.entries) throw new IOException("Whole WhatsHap tree entry capacity exceeded");
                result.put(member(root.relativize(path).toString().replace('\\', '/')), entry);
            }
            @Override public FileVisitResult preVisitDirectory(Path path, BasicFileAttributes attributes) throws IOException {
                if (!path.equals(root)) add(path, new Entry("directory", null, mode(path), null));
                return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult visitFile(Path path, BasicFileAttributes attributes) throws IOException {
                if (attributes.isSymbolicLink()) add(path, new Entry("symlink", null, mode(path), Files.readSymbolicLink(path).toString()));
                else {
                    var identity = identity(path, limits.fileBytes, check); bytes[0] = Math.addExact(bytes[0], identity.pin().bytes());
                    if (bytes[0] > limits.treeBytes) throw new IOException("Whole WhatsHap tree byte capacity exceeded");
                    add(path, new Entry("file", identity.pin(), identity.mode(), null));
                }
                return FileVisitResult.CONTINUE;
            }
        });
        return Map.copyOf(result);
    }
    static void verifySource(Map<String, Entry> installed, Map<?, ?> payload, Limits limits) throws IOException {
        var expected = new TreeMap<String, Entry>(); var directories = new HashSet<String>();
        if (payload.size() > limits.entries) throw new IOException("Complete source profile capacity exceeded");
        for (var row : payload.entrySet()) {
            String name = member(text(row.getKey())); var spec = object(row.getValue());
            expected.put(name, new Entry("file", fingerprint(spec, limits.fileBytes), (int)integer(spec.get("mode"), 0, 0777), null)); parents(name, directories);
        }
        for (var item : installed.entrySet()) {
            if (item.getValue().kind().equals("directory")) {
                if (!directories.remove(item.getKey())) throw new IOException("Unexpected complete original source directory");
            } else if (!item.getValue().equals(expected.remove(item.getKey()))) throw new IOException("Installed source differs from independent release payload: " + item.getKey());
        }
        if (!expected.isEmpty() || !directories.isEmpty()) throw new IOException("Missing complete independently pinned original source entries");
    }
    static void verifyVenvLayout(Path venv, Path host, Map<String, Entry> installed, Set<String> payload,
            Set<String> wheelDirectories, Set<String> distributions) throws IOException {
        var allowed = new HashSet<String>(); var directories = new HashSet<>(Set.of("bin", "include", "include/python3.11", "lib", "lib/python3.11", SITE.substring(0, SITE.length() - 1)));
        for (String name : payload) allowed.add(SITE + name);
        for (String name : wheelDirectories) directories.add(SITE + name);
        allowed.addAll(List.of("pyvenv.cfg", "bin/Activate.ps1", "bin/activate", "bin/activate.csh", "bin/activate.fish", "bin/f2py", "bin/faidx", "bin/pulptest", "bin/whatshap"));
        for (String distribution : distributions)
            for (String name : List.of("RECORD", "INSTALLER", "REQUESTED", "direct_url.json")) allowed.add(SITE + distribution + "/" + name);
        var links = Map.of("bin/python", "python3.11", "bin/python3", "python3.11", "bin/python3.11", host.toString(), "lib64", "lib");
        for (var item : installed.entrySet()) {
            String name = item.getKey(); Entry value = item.getValue();
            if (value.kind().equals("symlink")) {
                if (!Objects.equals(links.get(name), value.target())) throw new IOException("Unqualified WhatsHap runtime link: " + name);
            } else if (value.kind().equals("directory")) {
                if (!directories.contains(name)) throw new IOException("Unexpected WhatsHap environment directory: " + name);
            } else if (!allowed.contains(name)) throw new IOException("Unexpected WhatsHap installed file/code outside original payload: " + name);
        }
        // pip may omit an explicit empty archive directory (biopython.libs).
        // Required file presence already requires every nonempty parent; empty
        // original directories are allowed without inventing installed entries.
        if (!installed.keySet().containsAll(allowed) || !installed.keySet().containsAll(links.keySet()))
            throw new IOException("Incomplete original WhatsHap environment layout");
        verifyConfiguration(utf8(bytes(venv.resolve("pyvenv.cfg"), 65536)), venv, host);
    }
    static void verifyConfiguration(String text, Path venv, Path host) throws IOException {
        var fields = new TreeMap<String, String>();
        for (String line : text.lines().toList()) {
            int equals = line.indexOf(" = ");
            if (equals < 1 || fields.put(line.substring(0, equals), line.substring(equals + 3)) != null)
                throw new IOException("Invalid/duplicate original CPython venv configuration field");
        }
        var expected = Map.of("home", host.getParent().toString(), "version", "3.11.11",
                "include-system-site-packages", "false", "executable", host.toString(),
                "command", host + " -m venv --without-pip " + venv);
        if (!fields.equals(expected)) throw new IOException("WhatsHap original CPython venv search-path/version configuration differs");
    }
}
