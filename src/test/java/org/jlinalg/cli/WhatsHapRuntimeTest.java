/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.compress.archivers.zip.ZipArchiveEntry;
import org.apache.commons.compress.archivers.zip.ZipArchiveOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

/** Portable contract tests do not claim original runtime or Linux execution. */
class WhatsHapRuntimeTest {
    @TempDir Path temporary;
    private int number;
    private static WhatsHapRuntime.Limits limits(int entries, long bytes) {
        return new WhatsHapRuntime.Limits(entries, bytes, bytes, bytes);
    }
    private Path wheel(List<String> names, List<String> contents) throws IOException {
        Path archive = temporary.resolve("original-" + number++ + ".whl");
        try (var zip = new ZipArchiveOutputStream(archive)) {
            for (int i = 0; i < names.size(); i++) {
                var entry = new ZipArchiveEntry(names.get(i)); entry.setUnixMode(0100644);
                zip.putArchiveEntry(entry); zip.write(contents.get(i).getBytes(StandardCharsets.UTF_8)); zip.closeArchiveEntry();
            }
        }
        return archive;
    }
    private Path site() throws IOException { return Files.createDirectory(temporary.resolve("site-" + number++)); }
    private static void file(Path site, String name, String content) throws IOException {
        Path target = site.resolve(name); Files.createDirectories(target.getParent()); Files.writeString(target, content);
        if (target.getFileSystem().supportedFileAttributeViews().contains("posix"))
            Files.setPosixFilePermissions(target, java.nio.file.attribute.PosixFilePermissions.fromString("rw-r--r--"));
    }
    @Test void wholeOriginalPayloadAndVendoredRecordsAreIndependentlyChecked() throws Exception {
        var names = List.of("pkg/module.py", "pkg/_vendor/lib.dist-info/RECORD", "pkg-1.dist-info/RECORD");
        Path wheel = wheel(names, List.of("original", "original vendored record", "original top record")), site = site();
        file(site, names.get(0), "original"); file(site, names.get(1), "original vendored record");
        file(site, names.get(2), "pip rewritten top record");
        var result = WhatsHapRuntime.verifyWheel(wheel, site, limits(100, 10000), () -> {});
        assertEquals(3, result.regularFiles()); assertEquals(2, result.files().size());
        assertEquals(Set.of("pkg-1.dist-info"), result.distributions());
        file(site, names.get(1), "changed vendored record");
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(wheel, site, limits(100, 10000), () -> {}));
    }
    @Test void ChangedInstalledCodeCannotBeBlessedByARefreshedCapturedInventory() throws Exception {
        Path wheel = wheel(List.of("pkg/a.py", "pkg/z.py"), List.of("original first", "original last")), site = site();
        file(site, "pkg/a.py", "original first"); file(site, "pkg/z.py", "changed last");
        var forgedSnapshot = WhatsHapRuntime.snapshot(site, limits(100, 10000), () -> {});
        assertEquals(3, forgedSnapshot.size());
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(wheel, site, limits(100, 10000), () -> {}));
    }
    @Test void repeatedAndUnsafeArchivePathsRefuseWholeAdmission() throws Exception {
        Path site = site(); file(site, "a", "A");
        Path repeated = wheel(List.of("a", "a"), List.of("A", "A"));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(repeated, site, limits(100, 1000), () -> {}));
        for (String name : List.of("../outside", "/absolute", "pkg/../outside", "pkg\\outside")) {
            Path archive = wheel(List.of(name), List.of("A"));
            assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(archive, site, limits(100, 1000), () -> {}));
        }
    }
    @Test void allDecodedBytesAndLateMembersRespectDeclaredCapacities() throws Exception {
        Path wheel = wheel(List.of("a", "b"), List.of("A", "BBBB")), site = site(); file(site, "a", "A"); file(site, "b", "BBBB");
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(wheel, site, limits(1, 100), () -> {}));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(wheel, site, limits(100, 4), () -> {}));
        assertEquals(2, WhatsHapRuntime.verifyWheel(wheel, site, limits(2, 5), () -> {}).regularFiles());
    }
    @Test void missingFinalPayloadAndUnsupportedDataRelocationRefuseAdmission() throws Exception {
        Path wheel = wheel(List.of("a", "b"), List.of("A", "B")), site = site(); file(site, "a", "A");
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(wheel, site, limits(100, 1000), () -> {}));
        Path data = wheel(List.of("pkg.data/scripts/script"), List.of("source"));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(data, site, limits(100, 1000), () -> {}));
    }
    private static String configuration(Path venv, Path host) {
        return "home = " + host.getParent() + "\ninclude-system-site-packages = false\nversion = 3.11.11\nexecutable = " + host
                + "\ncommand = " + host + " -m venv --without-pip " + venv + "\n";
    }
    @Test void originalVenvConfigurationKeepsExactVersionAndIsolatedSearchPath() throws Exception {
        Path host = temporary.resolve("host/bin/python3.11"), venv = temporary.resolve("venv");
        String expected = configuration(venv, host); WhatsHapRuntime.verifyConfiguration(expected, venv, host);
        for (String changed : List.of(expected.replace("= false", "= true"), expected.replace("3.11.11", "3.11.10"),
                expected + "home = other\n", expected + "unknown = true\n", expected.replace("--without-pip", "--system-site-packages")))
            assertThrows(IOException.class, () -> WhatsHapRuntime.verifyConfiguration(changed, venv, host));
    }
    @Test void sourceFilesMustMatchIndependentPayloadRatherThanCapturedHash() throws Exception {
        Path root = site(); file(root, "package/a.py", "original");
        var original = WhatsHapRuntime.snapshot(root, limits(100, 10000), () -> {});
        var row = original.get("package/a.py"); int mode = row.mode() < 0 ? 0644 : row.mode();
        var profile = Map.of("package/a.py", Map.of("bytes", row.pin().bytes(), "sha256", row.pin().sha256(), "mode", mode));
        var portable = new TreeMap<>(original); portable.put("package/a.py", new NextflowFiles.Entry("file", row.pin(), mode, null));
        WhatsHapRuntime.verifySource(portable, profile, limits(100, 10000));
        file(root, "package/a.py", "changed"); var changed = new TreeMap<>(WhatsHapRuntime.snapshot(root, limits(100, 10000), () -> {}));
        var modified = changed.get("package/a.py"); changed.put("package/a.py", new NextflowFiles.Entry("file", modified.pin(), mode, null));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifySource(changed, profile, limits(100, 10000)));
    }
    @Test void sourceMissingExtraAndNonregularEntriesRefuseWholeAdmission() throws Exception {
        var p = new NextflowFiles.Pin(1, "a".repeat(64)); var original = new NextflowFiles.Entry("file", p, 0644, null);
        var payload = Map.of("a", Map.of("bytes", 1, "sha256", p.sha256(), "mode", 0644));
        WhatsHapRuntime.verifySource(Map.of("a", original), payload, limits(100, 1000));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifySource(Map.of(), payload, limits(100, 1000)));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifySource(Map.of("a", original, "extra", original), payload, limits(100, 1000)));
        assertThrows(IOException.class, () -> WhatsHapRuntime.verifySource(Map.of("a", new NextflowFiles.Entry("symlink", null, 0777, "elsewhere")), payload, limits(100, 1000)));
    }
    @Test void inventoryRejectsLateWholeByteAndEntryOverflows() throws Exception {
        Path root = site(); file(root, "a", "A"); file(root, "b", "BB");
        assertThrows(IOException.class, () -> WhatsHapRuntime.snapshot(root, limits(1, 1000), () -> {}));
        assertThrows(IOException.class, () -> WhatsHapRuntime.snapshot(root, limits(10, 2), () -> {}));
        assertEquals(2, WhatsHapRuntime.snapshot(root, limits(2, 3), () -> {}).size());
    }
    @Test void malformedInventoryKindsPathsAndPinsRefuseAdmission() {
        var l = limits(100, 1000);
        for (Object value : List.of(Map.of("../escape", Map.of("kind", "directory", "mode", 0755)),
                Map.of("a", Map.of("kind", "socket", "mode", 0644)),
                Map.of("a", Map.of("kind", "file", "mode", 0644, "pin", Map.of("bytes", 1, "sha256", "invalid")))))
            assertThrows(IOException.class, () -> WhatsHapRuntime.installedEntries(value, l));
    }
    @Test void cancellationAndInvalidCapacitiesCannotProduceAPrefix() throws Exception {
        Path site = site(), archive = wheel(List.of("a"), List.of("A")); file(site, "a", "A");
        assertThrows(IllegalStateException.class, () -> WhatsHapRuntime.verifyWheel(archive, site, limits(100, 1000), () -> {throw new IllegalStateException("cancelled");}));
        assertThrows(IllegalArgumentException.class, () -> new WhatsHapRuntime.Limits(0, 1, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> new WhatsHapRuntime.Limits(1, 1, 2, 1));
    }
    @Test void onlyTopLevelDistributionRecordsMayBeRewritten() {
        assertTrue(WhatsHapRuntime.rewrittenRecord("pkg-1.dist-info/RECORD"));
        assertFalse(WhatsHapRuntime.rewrittenRecord("pkg/_vendor/lib-1.dist-info/RECORD"));
        assertFalse(WhatsHapRuntime.rewrittenRecord("pkg-1.dist-info/RECORD.py"));
    }
    @Test void evenRewrittenRecordArchiveBytesMustPassCompleteCrc() throws Exception {
        Path archive = temporary.resolve("crc.whl"), site = site();
        byte[] payload = "CRC_CONTROL_RECORD_PAYLOAD".getBytes(StandardCharsets.UTF_8);
        try (var zip = new ZipArchiveOutputStream(archive)) {
            var entry = new ZipArchiveEntry("pkg-1.dist-info/RECORD"); entry.setMethod(java.util.zip.ZipEntry.STORED); entry.setUnixMode(0100644);
            zip.putArchiveEntry(entry); zip.write(payload); zip.closeArchiveEntry();
        }
        byte[] bytes = Files.readAllBytes(archive); int found = -1;
        for (int i = 0; i <= bytes.length - payload.length; i++)
            if (Arrays.equals(Arrays.copyOfRange(bytes, i, i + payload.length), payload)) { found = i; break; }
        assertTrue(found >= 0); bytes[found] ^= 1; Files.write(archive, bytes);
        var error = assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(archive, site, limits(100, 10000), () -> {}));
        assertTrue(error.getMessage().contains("CRC"));
    }
    @Test void archiveSymlinksAndPrivilegedModesNeverReachInstalledTargets() throws Exception {
        Path site = site();
        for (int mode : List.of(0120777, 0104644, 0010644)) {
            Path archive = temporary.resolve("mode-" + mode + ".whl");
            try (var zip = new ZipArchiveOutputStream(archive)) {
                var entry = new ZipArchiveEntry("target"); entry.setUnixMode(mode);
                zip.putArchiveEntry(entry); zip.write(new byte[]{1}); zip.closeArchiveEntry();
            }
            var error = assertThrows(IOException.class, () -> WhatsHapRuntime.verifyWheel(archive, site, limits(100, 10000), () -> {}));
            assertTrue(error.getMessage().contains("mode"));
        }
    }
}
