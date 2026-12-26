/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Join explicitly supplied effect-allele frequencies to one study in canonical allele orientation. */
final class MetalFrequencyMap {
    private record Entry(String alleles, double frequency) {}
    private final Map<String,Entry> entries = new HashMap<>();
    private final Impute5Original.Pin pin;
    private final int study;
    int matched;

    MetalFrequencyMap(Map<String,String> options, int studies, MetalInputMode mode) throws IOException {
        study = PhmTables.positive(FollowupSupport.required(options,"frequency-study"),"frequency-study");
        if (study>studies) throw new IOException("Frequency study index exceeds the number of inputs");
        pin = PhmTables.input(options,"frequency-map");
        try (var reader = FollowupSupport.textReader(pin.path())) {
            if (!"MARKER\tALLELE1\tALLELE2\tFREQ\tSTRAND".equals(reader.readLine()))
                throw new IOException("Expected MARKER, ALLELE1, ALLELE2, FREQ and STRAND in the tab-separated frequency map");
            int line = 1;
            for (String text; (text=reader.readLine())!=null;) {
                line++;
                String[] r = text.split("\t",-1);
                if (r.length!=5 || r[0].isBlank() || r[0].chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                    throw new IOException("Invalid frequency record at line " + line);
                var orientation = mode.orientation(r[1],r[2],r[4]);
                double f = MetalNative.decimal(r[3],"reference frequency");
                if (f<0 || f>1) throw new IOException("Reference frequency outside [0,1] for " + r[0]);
                var entry = new Entry(orientation.alleles(),orientation.swap() ? 1-f : f);
                if (entries.putIfAbsent(r[0],entry)!=null) throw new IOException("Duplicate frequency marker " + r[0]);
            }
        }
        if (entries.isEmpty()) throw new IOException("No reference frequencies");
        pin.check();
    }

    boolean targets(int index) { return index+1==study; }

    double lookup(String id, String alleles, boolean count) throws IOException {
        Entry entry = entries.get(id);
        if (entry==null) throw new IOException("Missing reference frequency for " + id);
        if (!entry.alleles.equals(alleles)) throw new IOException("Incompatible reference alleles for " + id);
        if (count) matched++;
        return entry.frequency;
    }

    void check(Map<String,Object> manifest, List<String> warnings) throws IOException {
        pin.check();
        manifest.put("frequency_map_sha256",pin.sha256());
        manifest.put("frequency_map_rows",entries.size());
        manifest.put("frequencies_filled",matched);
        warnings.add("Filled " + matched + " missing frequencies in study " + study
                + " from the supplied map. Verify genome build, population, release and strand alignment before interpretation.");
    }
}
