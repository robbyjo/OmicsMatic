/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.HaprohInference.*;

final class HaprohPanel {
    private HaprohPanel() {}

    static Panel read(Path file, Mode mode) throws IOException {
        List<Marker> rows = new ArrayList<>();
        int states = -1;
        try (var reader = FollowupSupport.textReader(file)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty haplotype panel");
            var names = Arrays.asList(header.split("\t",-1));
            var required = new ArrayList<>(List.of("pos","map","ref","alt","haplotypes"));
            required.addAll(mode == Mode.READCOUNTS ? List.of("ref_count","alt_count") : List.of("target"));
            if (new HashSet<>(names).size()!=names.size() || !names.containsAll(required))
                throw new IOException("Expected unique panel columns including " + required);
            int ip=names.indexOf("pos"), im=names.indexOf("map"), ih=names.indexOf("haplotypes");
            int ir=names.indexOf("ref"), ia=names.indexOf("alt"), it=names.indexOf("target");
            int ic0=names.indexOf("ref_count"), ic1=names.indexOf("alt_count");
            for (String line; (line=reader.readLine())!=null;) {
                int n = rows.size()+2;
                String[] f = line.split("\t",-1);
                if (f.length!=names.size() || f[ir].isBlank() || f[ia].isBlank() || f[ir].equals(f[ia]))
                    throw new IOException("Invalid marker columns or distinct aligned alleles at panel line " + n);
                String hap = f[ih];
                if (states<0) states=hap.length();
                if (states<2 || hap.length()!=states) throw new IOException("Inconsistent reference haplotype count at line " + n);
                int altCount=0;
                long[] bits = new long[(states+63)>>>6];
                for (int j=0; j<states; j++) {
                    if (hap.charAt(j)=='1') { bits[j>>>6] |= 1L<<(j&63); altCount++; }
                    else if (hap.charAt(j)!='0') throw new IOException("Expected complete reference 0/1 calls at line " + n);
                }
                int depth=0, obs;
                if (mode==Mode.READCOUNTS) {
                    int ref=Integer.parseInt(f[ic0]); obs=Integer.parseInt(f[ic1]); depth=Math.addExact(ref,obs);
                    if (ref<0 || obs<0 || depth==0) throw new IOException("Expected nonnegative counts and positive depth at line " + n);
                } else {
                    obs=Integer.parseInt(f[it]);
                    if (obs<0 || obs>(mode==Mode.HAPLOID ? 1 : 2)) throw new IOException("Invalid observed allele or genotype at line " + n);
                }
                append(rows, new Marker(Long.parseLong(f[ip]),Double.parseDouble(f[im]),bits,altCount,obs,depth));
            }
        }
        return new Panel(rows,states);
    }

    static void append(List<Marker> rows, Marker marker) throws IOException {
        if (!Double.isFinite(marker.map()) || marker.position() < 1)
            throw new IOException("Expected finite Morgan map and positive physical position");
        if (!rows.isEmpty()) {
            Marker previous = rows.get(rows.size()-1);
            if (marker.position() <= previous.position() || marker.map() < previous.map())
                throw new IOException("Expected unique, increasing positions and nondecreasing map at " + marker.position());
        }
        rows.add(marker);
    }
}
