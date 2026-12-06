/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.omics.contact.JuicerHic8;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;

/** Source files may record the filename of a chromosome-sizes file as the header genome. */
final class WashuContactsAssembly {
    private WashuContactsAssembly() {}
    // Full UCSC bigZips/{hg19,hg38}.chrom.sizes, hashed in 1..22,X,Y order as name<TAB>length<LF>.
    private static final Map<String,String> HUMAN = Map.of(
            "5119a2e55081cd9b955336f81e3a0185aaebab012fda42febb9ca1e9a2171540", "hg19",
            "ec5c2bd82b356de7b1c7b99af064e9d2905191d43713456c5d92721e7c627840", "hg38");

    static Map<String,String> verify(String raw, List<JuicerHic8.Chromosome> chromosomes, String requested) throws IOException {
        var lengths = new HashMap<String,Integer>();
        for (var chr : chromosomes) {
            String name = chr.name().startsWith("chr") ? chr.name().substring(3) : chr.name();
            if (lengths.putIfAbsent(name, chr.length()) != null) lengths.put(name, -1);
        }
        var encoded = new StringBuilder();
        for (int i = 1; i <= 24; i++) {
            String name = i == 23 ? "X" : i == 24 ? "Y" : Integer.toString(i);
            int length = lengths.getOrDefault(name, -1);
            if (length <= 0) { encoded.setLength(0); break; }
            encoded.append(name).append('\t').append(length).append('\n');
        }
        String hash;
        try {
            hash = encoded.isEmpty() ? "" : HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256")
                    .digest(encoded.toString().getBytes(StandardCharsets.US_ASCII)));
        } catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
        String identified = HUMAN.get(hash);
        String label = raw.isBlank() || raw.chars().anyMatch(Character::isWhitespace) ? raw : WashuRegion.genome(raw);
        if (HUMAN.containsValue(label) && identified != null && !label.equals(identified))
            throw new IOException("The .hic genome header and stored canonical chromosome lengths disagree");
        if (requested != null) {
            String wanted = WashuRegion.genome(requested);
            if (HUMAN.containsValue(wanted) && !hash.isEmpty() && !wanted.equals(identified))
                throw new IOException("Requested assembly " + requested + " differs from the complete canonical chromosome length dictionary");
            if (!wanted.equals(label) && !wanted.equals(identified))
                throw new IOException("Requested assembly " + requested + " differs from .hic header " + raw
                        + " and its chromosome dictionary");
        }
        var result = new LinkedHashMap<String,String>();
        result.put("hic_genome_header", raw);
        result.put("genome", identified != null ? identified : raw);
        if (!hash.isEmpty()) result.put("canonical_chromosome_lengths_sha256", hash);
        result.put("genome_evidence", identified != null ? "complete autosome, X and Y length dictionary" : "embedded header label");
        return result;
    }
}
