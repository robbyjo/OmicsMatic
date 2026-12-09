/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class ClassicGermlineCli {
    private ClassicGermlineCli() {}
    static final String HELP = """
            germline-ibd call --ped FILE --map FILE --out NEW
              [--bits 128] [--min-length 3] [--err-hom 1] [--err-het 0]
              [--extension haplotype|genotype] [--haploid true|false]
            germline-ibd original --help
            Supply a phased, biallelic PLINK PED and a four-column MAP on one chromosome.
            The length threshold is in cM when both endpoints have a map value, otherwise MB.
            Read the units, terminal marker counts and homozygosity warnings with segments.tsv.
            """;
    private static final Set<String> OPTIONS = Set.of("ped","map","out","bits","min-length","err-hom","err-het","extension","haploid");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || isHelp(args[0])) { out.print(HELP); return 0; }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("original")) return ClassicGermlineOriginal.run(tail, out, err);
        if (!args[0].equals("call")) { err.println("FAIL2. Choose germline-ibd call or original."); return 2; }
        if (tail.length == 1 && isHelp(tail[0])) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(tail, OPTIONS);
            return VariantScoreAnalysis.execute("germline-ibd", "call", options, out, err,
                    (dir, manifest, warnings) -> call(options, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See germline-ibd --help.");
            return 2;
        }
    }

    private static boolean isHelp(String arg) { return Set.of("--help", "-h", "help").contains(arg); }

    static ClassicGermlineCaller.Settings settings(Map<String,String> options) {
        String extension = options.getOrDefault("extension", "haplotype");
        if (!Set.of("genotype", "haplotype").contains(extension))
            throw new IllegalArgumentException("--extension requires haplotype or genotype.");
        double minLength = FollowupSupport.number(options, "min-length", 3);
        if (minLength < 0) throw new IllegalArgumentException("--min-length must be nonnegative.");
        int bits = FollowupSupport.integer(options, "bits", 128, 1, Integer.MAX_VALUE);
        int errHom = FollowupSupport.integer(options, "err-hom", 1, 0, Integer.MAX_VALUE);
        int errHet = FollowupSupport.integer(options, "err-het", 0, 0, Integer.MAX_VALUE);
        return new ClassicGermlineCaller.Settings(bits, minLength, errHom, errHet,
                extension.equals("haplotype"), FollowupSupport.bool(options, "haploid", false));
    }

    private static void call(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var params = settings(options);
        var paths = new LinkedHashMap<String,Path>();
        for (String key : List.of("ped", "map")) {
            Path p = Path.of(FollowupSupport.required(options, key));
            if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --" + key + " file. Restore " + p + " and retry.");
            paths.put(key, p);
            manifest.put(key + "_sha256", FollowupSupport.hash(p));
        }
        var input = ClassicGermlineInput.read(paths.get("ped"), paths.get("map"));
        try (var raw = Files.newBufferedWriter(dir.resolve("segments.match"));
             var table = Files.newBufferedWriter(dir.resolve("segments.tsv"))) {
            var caller = new ClassicGermlineCaller(input, params, raw, table);
            caller.run();
            manifest.put("release", "GERMLINE 1.5.3");
            manifest.put("archive_sha256", "fd54d81ddcf2c20a5ad1741d8ccd87c23b440070b2dbff13fee2b7bd4b873378");
            manifest.put("samples", input.people.size());
            manifest.put("markers", input.markers.size());
            manifest.put("extension", params.haplotypeExtension() ? "haplotype" : "genotype");
            manifest.put("bits", params.bits()); manifest.put("min_length", params.minLength());
            manifest.put("err_hom", params.errHom()); manifest.put("err_het", params.errHet()); manifest.put("haploid", params.haploid());
            manifest.put("slices", caller.slices); manifest.put("segments", caller.segments);
            manifest.put("physical_mb_segments", caller.physicalLengths);
            manifest.put("padded_marker_counts", caller.paddedCounts);
            if (caller.segments == 0)
                warnings.add("No segments met the criteria. Check phasing, seed size, map units and minimum length. The final slice cannot seed a segment.");
            if (caller.paddedCounts > 0)
                warnings.add(caller.paddedCounts + " terminal marker counts include padding. Use marker IDs to count observed loci at those endpoints.");
            if (caller.physicalLengths > 0)
                warnings.add(caller.physicalLengths + " intervals use physical MB. Examine their endpoint map values before interpreting the length threshold as cM.");
            if (caller.segments > 0)
                warnings.add("The two upstream homozygosity flags describe the last complete matched slice. Use per-locus calls to assess homozygosity across the whole interval.");
        }
        for (var item : paths.entrySet()) {
            if (!FollowupSupport.hash(item.getValue()).equals(manifest.get(item.getKey() + "_sha256")))
                throw new IOException("Input changed during analysis: " + item.getValue());
        }
    }
}
