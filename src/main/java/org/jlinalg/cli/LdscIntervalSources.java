/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.LdscIntervals;
import org.jlinalg.genetics.LdscIntervals.Region;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Resolve named tracks and retain only the requested chromosome's interval unions. */
final class LdscIntervalSources {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Set<String> RESERVED = Set.of("chr","bp","snp","cm","variant","coordinate");
    private final Map<String,String> hashes = new LinkedHashMap<>();
    private final Map<String,List<Locus>> genes = new HashMap<>();
    private final List<String> warnings;

    record Track(String name, String type, LdscIntervals index, int window, int rows, int onChromosome) {}
    private record Spec(String name, Path path, boolean bed, int window) {}
    private record Locus(String chromosome, int first, int last) {}

    LdscIntervalSources(List<String> warnings) { this.warnings = warnings; }

    Path pin(Path p) throws IOException {
        Path file = p.toAbsolutePath().normalize();
        if (!Files.isRegularFile(file) || !Files.isReadable(file))
            throw new Unavailable("Cannot read " + file);
        if (!hashes.containsKey(file.toString())) hashes.put(file.toString(), hash(file));
        return file;
    }

    void verify(Map<String,Object> manifest) throws IOException {
        for (var input : hashes.entrySet())
            if (!input.getValue().equals(hash(Path.of(input.getKey()))))
                throw new IOException("Input changed during annotation: " + input.getKey());
        manifest.put("reference_inputs_sha256", hashes);
    }

    static String[] fields(String line) {
        if (line.indexOf('\uFFFD') >= 0 || line.indexOf('\0') >= 0)
            throw new IllegalArgumentException("Invalid UTF-8 or NUL in tabular input");
        return SPACE.split(line.strip());
    }

    static int integerField(String field) {
        try {
            if (field.isEmpty() || !field.chars().allMatch(c -> c >= '0' && c <= '9'))
                throw new NumberFormatException();
            return Integer.parseInt(field);
        } catch (NumberFormatException e) {
            throw new IllegalArgumentException("Expected nonnegative 32-bit integer, found " + field);
        }
    }

    static String chromosome(String s) {
        String name = s.startsWith("chr") ? s.substring(3) : s;
        if (name.isEmpty() || name.equals(".") || name.startsWith("chr")
                || (name.startsWith("0") && name.chars().allMatch(Character::isDigit)))
            throw new IllegalArgumentException("Invalid chromosome " + s);
        return name;
    }

    @FunctionalInterface private interface Read { void accept(String row, int n) throws IOException; }

    private static void read(Path path, boolean bed, Read read) throws IOException {
        try (var in = textReader(path)) {
            int line = 0, records = 0;
            for (String s; (s = in.readLine()) != null;) {
                line++;
                if (line == 1 && s.startsWith("\uFEFF")) s = s.substring(1);
                if (s.isBlank() || s.startsWith("#") || bed && (s.startsWith("track ") || s.startsWith("browser ")))
                    continue;
                try {
                    read.accept(s, ++records);
                } catch (IllegalArgumentException ex) {
                    throw new IOException(path + " line " + line + ": " + ex.getMessage(), ex);
                }
            }
            if (records == 0) throw new IOException("No data in " + path);
        }
    }

    private List<Spec> specs(Map<String,String> opts) throws IOException {
        var result = new ArrayList<Spec>();
        if (opts.containsKey("annotations")) {
            for (String key : List.of("bed-file","name","gene-set-file","windowsize"))
                if (opts.containsKey(key)) throw new IOException("Remove --" + key + " when using --annotations");
            manifest(pin(Path.of(required(opts, "annotations"))), result);
        } else {
            boolean bed = opts.containsKey("bed-file");
            if (bed == opts.containsKey("gene-set-file") || bed && opts.containsKey("windowsize"))
                throw new IOException("Use --bed-file alone or --gene-set-file with --windowsize");
            result.add(new Spec(opts.getOrDefault("name","ANNOT"),
                    Path.of(required(opts, bed ? "bed-file" : "gene-set-file")), bed,
                    bed ? 0 : integerField(required(opts, "windowsize"))));
        }
        return result;
    }

    private void manifest(Path path, List<Spec> specs) throws IOException {
        read(path, false, (line, n) -> {
            if (n == 1) {
                if (!line.equals("annotation\tbed\tgene_set\twindow"))
                    throw new IllegalArgumentException("Use tab-separated annotation, bed, gene_set, window");
                return;
            }
            String[] f = line.split("\t", -1);
            if (f.length != 4 || Arrays.stream(f).anyMatch(v -> v.isBlank() || !v.equals(v.strip())))
                throw new IllegalArgumentException("Require four fields, with . for unused fields");
            boolean bed = !f[1].equals(".");
            if (bed != f[2].equals(".") || bed != f[3].equals("."))
                throw new IllegalArgumentException("Choose one BED or one gene set with window");
            specs.add(new Spec(f[0], path.resolveSibling(bed ? f[1] : f[2]), bed, bed ? 0 : integerField(f[3])));
        });
        if (specs.isEmpty()) throw new IOException("Empty annotation manifest");
    }

    private void coordinates(Path path) throws IOException {
        var header = new ArrayList<String>();
        read(path, false, (line, n) -> {
            String[] f = fields(line);
            if (n == 1) {
                Collections.addAll(header, f);
                if (!header.containsAll(List.of("GENE","CHR","START","END")) || new HashSet<>(header).size() != f.length)
                    throw new IllegalArgumentException("Require unique coordinate columns including GENE CHR START END");
                return;
            }
            if (f.length != header.size()) throw new IllegalArgumentException("Coordinate row width differs from header");
            int start = integerField(f[header.indexOf("START")]), end = integerField(f[header.indexOf("END")]);
            if (start < 1 || start > end) throw new IllegalArgumentException("Require 1 <= START <= END");
            String gene = f[header.indexOf("GENE")];
            if (gene.equals(".")) throw new IllegalArgumentException("Missing gene identifier");
            genes.computeIfAbsent(gene, k -> new ArrayList<>())
                    .add(new Locus(chromosome(f[header.indexOf("CHR")]), start, end));
        });
        if (genes.isEmpty()) throw new IOException("No gene coordinates in " + path);
    }

    private Track bed(Spec spec, String chr) throws IOException {
        var hits = new ArrayList<Region>();
        int[] rows = {0};
        read(pin(spec.path), true, (line, n) -> {
            String[] f = fields(line);
            if (f.length < 3) throw new IllegalArgumentException("BED requires chromosome, start and end");
            var r = new Region(integerField(f[1]), integerField(f[2]));
            if (chromosome(f[0]).equals(chr)) hits.add(r);
            rows[0] = n;
        });
        return new Track(spec.name, "bed", new LdscIntervals(hits), 0, rows[0], hits.size());
    }

    private Track window(Spec spec, String chr, TableWriter audit) throws IOException {
        var selected = new LinkedHashSet<String>();
        read(pin(spec.path), false, (line, n) -> {
            String[] f = fields(line);
            if (f.length != 1 || f[0].equals(".") || !selected.add(f[0]))
                throw new IllegalArgumentException("Use one unique gene ID per line without a header");
        });
        var hits = new ArrayList<Region>();
        int missing = 0, rows = 0;
        for (String id : selected) {
            List<Locus> locations = genes.getOrDefault(id, List.of());
            rows += locations.size();
            int before = hits.size();
            for (Locus p : locations) if (p.chromosome.equals(chr))
                hits.add(Region.window(p.first, p.last, spec.window));
            int count = hits.size() - before;
            if (locations.isEmpty()) missing++;
            audit.printRecord(spec.name, id, locations.size(), count,
                    locations.isEmpty() ? "unmapped" : count == 0 ? "other_chromosome" : "included");
        }
        if (missing > 0) warnings.add("WARNING. " + spec.name + ": " + missing + " of " + selected.size()
                + " genes lack coordinates. Check gene-audit.tsv and match identifier versions before scoring.");
        return new Track(spec.name, "genes", new LdscIntervals(hits), spec.window, rows, hits.size());
    }

    List<Track> load(Map<String,String> opts, Path dir, String chr, boolean base) throws IOException {
        List<Spec> specs = specs(opts);
        var names = new HashSet<>(RESERVED);
        if (base) names.add("base");
        for (Spec spec : specs) {
            if (!spec.name.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*") || !names.add(spec.name.toLowerCase(Locale.ROOT)))
                throw new IOException("Duplicate, reserved or invalid annotation label " + spec.name);
        }
        if (specs.stream().anyMatch(s -> !s.bed)) coordinates(pin(Path.of(required(opts,"gene-coord-file"))));
        else if (opts.containsKey("gene-coord-file")) throw new IOException("Unused --gene-coord-file for BED inputs");
        var tracks = new ArrayList<Track>();
        try (var audit = output(dir, "gene-audit.tsv", "annotation","gene","loci","on_chromosome","status")) {
            for (Spec spec : specs) tracks.add(spec.bed ? bed(spec, chr) : window(spec, chr, audit));
        }
        return tracks;
    }
}
