/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** File naming and chromosome selection shared with MAPS.py and the original R caller. */
final class MapsInputs {
    private MapsInputs() {}

    record Preparation(String dataset, int binSize, int range, int autosomes, String sexChroms,
                       Path peaks, Path features, Path longDir, Path shortDir, List<String> chromosomes) {
        Path longFile(String chr) { return longDir.resolve(dataset + "." + chr + ".long.intra.bedpe"); }
        Path shortFile(String chr) { return shortDir.resolve(dataset + "." + chr + ".shrt.vip.bed"); }
        String regName(String chr, String group) { return rawName(chr, dataset + "." + binSize / 1000 + "k", group); }
        String qcName() { return dataset + ".maps.qc"; }
    }

    static String rawName(String chr, String dataset, String group) {
        return "reg_raw." + chr + "." + dataset + "." + group;
    }

    static String dataset(Map<String,String> opts) {
        String name = FollowupSupport.required(opts, "dataset");
        if (name.equals(".") || name.equals("..") || name.chars().anyMatch(c -> c < 32 || c == '/' || c == '\\'))
            throw new IllegalArgumentException("--dataset must be a filename component");
        return name;
    }

    static int positive(Map<String,String> opts, String key) {
        FollowupSupport.required(opts,key);
        return FollowupSupport.integer(opts,key,1,1,Integer.MAX_VALUE);
    }

    static String sex(Map<String,String> opts) {
        String value = opts.getOrDefault("sex-chroms","none");
        if (!Set.of("none","X","Y","XY").contains(value))
            throw new IllegalArgumentException("Use --sex-chroms none, X, Y or XY.");
        return value;
    }

    static List<String> chromosomes(int autosomes, String sex) {
        List<String> result = new ArrayList<>();
        for (int i=1;i<=autosomes;i++) result.add("chr"+i);
        if (sex.contains("X")) result.add("chrX");
        if (sex.contains("Y")) result.add("chrY");
        return List.copyOf(result);
    }

    static Path path(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
    }

    static Preparation preparation(Map<String,String> opts) {
        int autosomes = positive(opts,"autosomes");
        String sex = sex(opts);
        return new Preparation(dataset(opts), positive(opts,"bin-size"),
                FollowupSupport.integer(opts,"range",1000000,1,Integer.MAX_VALUE), autosomes, sex,
                path(opts,"peaks"),path(opts,"features"),path(opts,"long-dir"),path(opts,"short-dir"),
                chromosomes(autosomes,sex));
    }

    static Map<String,String> hashes(String operation, Map<String,String> opts) throws IOException {
        List<Path> files = new ArrayList<>();
        switch (operation) {
            case "prepare", "prepare-original" -> {
                var plan = preparation(opts);
                files.add(plan.peaks()); files.add(plan.features());
                for (String chr : plan.chromosomes()) { files.add(plan.longFile(chr)); files.add(plan.shortFile(chr)); }
            }
            case "fit-call-original" -> {
                Path dir=path(opts,"reg-dir");
                String id=dataset(opts);
                for (String chr : chromosomes(positive(opts,"autosomes"),sex(opts))) {
                    files.add(dir.resolve(rawName(chr,id,"and")));
                    files.add(dir.resolve(rawName(chr,id,"xor")));
                }
                if (opts.containsKey("filter")) files.add(path(opts,"filter"));
            }
            case "call-peaks" -> {
                Path manifest=path(opts,"fits"); files.add(manifest); files.addAll(MapsPeaks.inputs(manifest));
            }
            case "format-peaks", "format-peaks-original" -> files.add(path(opts,"peaks"));
            default -> throw new IllegalArgumentException("Unknown MAPS operation "+operation);
        }
        var hashes=new LinkedHashMap<String,String>();
        for (Path file : files) {
            if (!Files.exists(file)) throw new NoSuchFileException(file.toString());
            if (!Files.isRegularFile(file)) throw new IOException("Expected a regular input file: "+file);
            if (!hashes.containsKey(file.toString())) hashes.put(file.toString(),FollowupSupport.hash(file));
        }
        return hashes;
    }
}
