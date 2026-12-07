/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;

/** Preserve user paths while giving the original launchers simple, shell-safe filenames. */
final class MegaHitLibraries {
    record Library(String type, Path first, Path second) {}
    record FileInfo(Path path, String sha256, long reads, long bases, String compression) {}
    final List<Library> libraries = new ArrayList<>();
    final Map<Path,FileInfo> files = new LinkedHashMap<>();
    Path sheet;
    String sheetSha;

    static Path readable(Path path, String role) throws IOException {
        Path full = path.toAbsolutePath().normalize();
        if (!Files.exists(full)) throw new NoSuchFileException(role + " is missing at " + full);
        if (!Files.isRegularFile(full) || !Files.isReadable(full)) throw new IOException(role + " must be a readable file: " + full);
        return full;
    }

    static MegaHitLibraries read(Map<String,String> options) throws IOException {
        MegaHitLibraries result = new MegaHitLibraries();
        if (options.containsKey("reads1") || options.containsKey("reads2")) {
            result.add("paired", Path.of(FollowupSupport.required(options, "reads1")),
                    Path.of(FollowupSupport.required(options, "reads2")));
        }
        for (String kind : List.of("interleaved", "single")) {
            if (options.containsKey(kind)) result.add(kind, Path.of(FollowupSupport.required(options, kind)), null);
        }
        if (options.containsKey("libraries")) {
            result.sheet = readable(Path.of(options.get("libraries")), "Library table");
            result.sheetSha = FollowupSupport.hash(result.sheet);
            try (BufferedReader reader = Files.newBufferedReader(result.sheet)) {
                if (!Objects.equals(reader.readLine(), "type\tread1\tread2"))
                    throw new IOException("Library TSV requires the header type<TAB>read1<TAB>read2");
                String line;
                int row = 1;
                while ((line = reader.readLine()) != null) {
                    row++;
                    if (line.isBlank()) continue;
                    String[] cells = line.split("\t", -1);
                    if (cells.length != 3 || cells[1].isBlank() || !(cells[0].equals("paired") ||
                            cells[0].equals("interleaved") || cells[0].equals("single")) ||
                            cells[0].equals("paired") == cells[2].isBlank())
                        throw new IOException("Malformed library TSV row " + row + ". Supply both reads for paired libraries and leave read2 empty otherwise");
                    Path base = result.sheet.getParent();
                    result.add(cells[0], base.resolve(cells[1]), cells[2].isBlank() ? null : base.resolve(cells[2]));
                }
            }
        }
        if (result.libraries.isEmpty()) throw new IOException("Supply paired, interleaved or single reads, directly or via --libraries TSV");
        return result;
    }

    private void add(String kind, Path first, Path second) throws IOException {
        FileInfo left = inspect(first);
        FileInfo right = second == null ? null : inspect(second);
        if (right != null && right.reads != left.reads)
            throw new IOException("Paired library has unequal read counts: " + left.path + " and " + right.path);
        if (kind.equals("interleaved") && left.reads % 2 != 0)
            throw new IOException("Interleaved library has an unpaired final record: " + left.path);
        libraries.add(new Library(kind, left.path, right == null ? null : right.path));
    }

    private FileInfo inspect(Path source) throws IOException {
        Path path = readable(source, "Read library");
        FileInfo known = files.get(path);
        if (known != null) return known;
        String sha = FollowupSupport.hash(path);
        long[] bases = {0};
        var scan = MegaHitSequences.scan(List.of(path), (name, comment, sequence, fastq) -> {
            if (sequence.isEmpty()) throw new IOException("Read has zero bases in " + path);
            bases[0] = Math.addExact(bases[0], sequence.length());
        });
        if (scan.truncatedQuality() || scan.records() == 0)
            throw new IOException("Expected complete FASTA/FASTQ records with matched FASTQ quality lengths in " + path);
        String compression = "";
        try (InputStream in = Files.newInputStream(path)) {
            byte[] b = in.readNBytes(3);
            if (b.length >= 2 && (b[0] & 255) == 31 && (b[1] & 255) == 139) compression = ".gz";
            else if (b.length == 3 && b[0] == 'B' && b[1] == 'Z' && b[2] == 'h') compression = ".bz2";
        }
        FileInfo info = new FileInfo(path, sha, scan.records(), bases[0], compression);
        files.put(path, info);
        return info;
    }

    List<String> originalArguments(Path work) throws IOException {
        Map<Path,Path> aliases = new LinkedHashMap<>();
        for (FileInfo info : files.values()) {
            Path alias = work.resolve("reads" + aliases.size() + ".fq" + info.compression);
            Files.createSymbolicLink(alias, info.path);
            aliases.put(info.path, alias);
        }
        List<String> args = new ArrayList<>();
        for (Library lib : libraries) {
            String flag = switch (lib.type) {
                case "paired" -> "-1";
                case "interleaved" -> "--12";
                default -> "-r";
            };
            args.addAll(List.of(flag, aliases.get(lib.first).toString()));
            if (lib.second != null) args.addAll(List.of("-2", aliases.get(lib.second).toString()));
        }
        return args;
    }

    List<Map<String,Object>> evidence() {
        List<Map<String,Object>> summary = new ArrayList<>();
        for (FileInfo file : files.values()) summary.add(Map.of("path", file.path.toString(),
                "sha256", file.sha256, "records", file.reads, "bases", file.bases));
        return summary;
    }

    void verifyUnchanged() throws IOException {
        for (FileInfo file : files.values())
            if (!file.sha256.equals(FollowupSupport.hash(file.path))) throw new IOException("Read file changed during execution: " + file.path);
        if (sheet != null && !sheetSha.equals(FollowupSupport.hash(sheet))) throw new IOException("Library table changed during execution: " + sheet);
    }
}
