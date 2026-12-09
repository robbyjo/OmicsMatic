/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** Complete phased PLINK calls on a single chromosome, in PED row order. */
final class ClassicGermlineInput {
    record Marker(String id, long bp, float cm) {}
    record Person(String family, String id, BitSet first, BitSet second) {}
    final String chromosome;
    final List<Marker> markers;
    final List<Person> people;

    private ClassicGermlineInput(String chromosome, List<Marker> markers, List<Person> people) {
        this.chromosome = chromosome;
        this.markers = markers;
        this.people = people;
    }

    static ClassicGermlineInput read(Path ped, Path map) throws IOException {
        List<Marker> markers = new ArrayList<>();
        Set<String> markerIds = new HashSet<>();
        String chromosome = null;
        float previousCm = 0;
        long previousBp = -1;
        try (var in = FollowupSupport.textReader(map)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] row = line.strip().split("\\s+");
                if (row.length != 4) throw new IOException("Expected four PLINK MAP fields: chromosome, marker, cM, bp.");
                if (chromosome == null) chromosome = row[0];
                if (!row[0].equals(chromosome)) throw new IOException("Supply one chromosome per analysis.");
                if (!markerIds.add(row[1])) throw new IOException("Repeated marker ID: " + row[1]);
                float cm = Float.parseFloat(row[2]);
                long bp = Long.parseLong(row[3]);
                if (!Float.isFinite(cm) || bp < 0 || bp <= previousBp || (cm > 0 && cm < previousCm))
                    throw new IOException("Supply increasing bp and ordered positive cM values at " + row[1]);
                if (cm > 0) previousCm = cm;
                previousBp = bp;
                markers.add(new Marker(row[1], bp, cm));
            }
        }
        if (markers.isEmpty()) throw new IOException("The PLINK MAP contains no markers.");
        fillMissingDistances(markers);
        List<Person> people = new ArrayList<>();
        Set<List<String>> ids = new HashSet<>();
        char[] firstAllele = new char[markers.size()];
        char[] otherAllele = new char[markers.size()];
        try (var in = FollowupSupport.textReader(ped)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                StringTokenizer fields = new StringTokenizer(line);
                if (fields.countTokens() != 6L + 2L * markers.size())
                    throw new IOException("Each PED row requires six pedigree fields and two phased alleles for every MAP marker.");
                String family = fields.nextToken(), id = fields.nextToken();
                if (!ids.add(List.of(family, id))) throw new IOException("Repeated family and individual ID: " + family + " " + id);
                for (int i = 0; i < 4; i++) fields.nextToken();
                var person = new Person(family, id, new BitSet(), new BitSet());
                for (int k = 0; k < markers.size(); k++) {
                    for (int h = 0; h < 2; h++) {
                        String token = fields.nextToken();
                        if (token.length() != 1 || token.charAt(0) > 126 || "0.Nn?-".indexOf(token.charAt(0)) >= 0)
                            throw new IOException("Supply complete one-character phased alleles at " + markers.get(k).id());
                        char value = token.charAt(0);
                        if (firstAllele[k] == 0) firstAllele[k] = value;
                        if (value != firstAllele[k]) {
                            if (otherAllele[k] == 0) otherAllele[k] = value;
                            if (value != otherAllele[k]) throw new IOException("More than two alleles at " + markers.get(k).id());
                            (h == 0 ? person.first() : person.second()).set(k);
                        }
                    }
                }
                people.add(person);
            }
        }
        if (people.isEmpty()) throw new IOException("The PED file has no individuals.");
        return new ClassicGermlineInput(chromosome, markers, people);
    }

    // Find the nearest originally positive coordinate strictly within 100 kb.
    private static void fillMissingDistances(List<Marker> markers) {
        int left = -1;
        for (int i = 0; i < markers.size();) {
            if (markers.get(i).cm() > 0) { left = i++; continue; }
            int right = i;
            while (right < markers.size() && markers.get(right).cm() <= 0) right++;
            while (i < right) {
                Marker m = markers.get(i);
                long dl = left >= 0 ? m.bp() - markers.get(left).bp() : Long.MAX_VALUE;
                long dr = right < markers.size() ? markers.get(right).bp() - m.bp() : Long.MAX_VALUE;
                float nearest = -1;
                if (Math.min(dl, dr) < 100_000) nearest = markers.get(dl < dr ? left : right).cm();
                markers.set(i++, new Marker(m.id(), m.bp(), nearest));
            }
        }
    }
}
