/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class CbioportalMutationRows {
    private CbioportalMutationRows() {}

    record Profile(Path file,long total,long written) {}

    static Profile profile(Path study,String profile) throws IOException {
        if (!profile.matches("[A-Za-z0-9][A-Za-z0-9_.-]*")) throw new IOException("Invalid mutation profile ID");
        String relative="profiles/"+profile+".tsv";
        long expected=-1, written=-1;
        try (var meta=IntogenTables.open(study.resolve("profiles.tsv"),
                List.of("stable_id","alteration_type","datatype","output_path","rows_read","rows_written"))) {
            for (var row:meta) if (profile.equals(row.get("stable_id"))) {
                if (expected>=0) throw new IOException("Duplicate mutation profile ID "+profile);
                if (!"MUTATION_EXTENDED".equals(row.get("alteration_type")) || !"MAF".equals(row.get("datatype")))
                    throw new IOException("Choose a mutation MAF profile");
                if (row.get("output_path").isBlank()) throw new VariantScoreAnalysis.Unavailable("Profile has not been retrieved. Rerun cbioportal retrieve with --profiles "+profile);
                if (!relative.equals(row.get("output_path").replace('\\','/'))) throw new IOException("Unexpected mutation profile path");
                expected=Long.parseLong(row.get("rows_read"));
                written=Long.parseLong(row.get("rows_written"));
                if (expected<0 || written<0 || written>expected) throw new IOException("Invalid mutation profile row counts");
            }
        }
        if (expected<0) throw new VariantScoreAnalysis.Unavailable("No profile "+profile+" in this study. Check profiles.tsv");
        return new Profile(study.resolve(relative),expected,written);
    }

    static Map<String,Integer> read(Path study,String profile,Set<String> samples,Map<String,Object> manifest) throws IOException {
        Profile verified=profile(study,profile);
        if (verified.total!=verified.written)
            throw new IOException("A cohort-wide mutation count requires the complete profile. Retrieve "+profile+" without --genes.");
        Path file=verified.file;
        var counts=new HashMap<String,Integer>();
        long read=0;
        try (var rows=IntogenTables.open(file,List.of("Tumor_Sample_Barcode"))) {
            for (var row:rows) {
                String id=CbioportalStudyInput.id(row,"Tumor_Sample_Barcode");
                if (!samples.contains(id)) throw new IOException("Mutation profile contains an unknown study sample: "+id);
                counts.merge(id,1,Math::addExact);
                read++;
            }
        }
        if (read!=verified.total) throw new IOException("Mutation profile row count differs from its retrieval ledger. Restore the complete profile.");
        manifest.put("mutation_profile_sha256",FollowupSupport.hash(file));
        manifest.put("mutation_rows",read);
        return counts;
    }
}
