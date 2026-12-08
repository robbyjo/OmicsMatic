/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.hapne;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;

/** Chromosome arms and genetic lengths shipped in HapNe 1.20240807. Both endpoints are inclusive. */
public final class HapNeRegions {
    private HapNeRegions() {}
    public record Arm(int chromosome,int from,int to,String name,double lengthCm) {
        public boolean contains(int start,int end) { return from <= start && end <= to; }
    }

    public static List<Arm> read(String build) throws IOException {
        if (!Set.of("grch37","grch38").contains(build))
            throw new IllegalArgumentException("Choose --build grch37 or grch38");
        String resource = "/org/jlinalg/hapne/regions_" + build + ".txt";
        var stream = HapNeRegions.class.getResourceAsStream(resource);
        if (stream == null) throw new IOException("Missing packaged arm definition " + resource);
        var arms = new ArrayList<Arm>();
        try (var in = new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8))) {
            if (!"CHR\tFROM_BP\tTO_BP\tNAME\tLENGTH".equals(in.readLine())) throw new IOException("Invalid regional map header");
            for (String line; (line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=5) throw new IOException("Invalid regional map row");
                arms.add(new Arm(Integer.parseInt(f[0]),Integer.parseInt(f[1]),Integer.parseInt(f[2]),f[3],Double.parseDouble(f[4])));
            }
        }
        if (arms.size()!=39) throw new IOException("Expected 39 HapNe chromosome arms");
        return List.copyOf(arms);
    }

    public static Map<Integer,List<Arm>> byChromosome(List<Arm> arms) {
        Map<Integer,List<Arm>> result = new HashMap<>();
        for (Arm arm : arms) result.computeIfAbsent(arm.chromosome(),c -> new ArrayList<>()).add(arm);
        return result;
    }

    public static int autosome(String chromosome) {
        String value = chromosome.startsWith("chr") ? chromosome.substring(3) : chromosome;
        try { int n = Integer.parseInt(value); return n >= 1 && n <= 22 ? n : 0; }
        catch (NumberFormatException otherContig) { return 0; }
    }
}
