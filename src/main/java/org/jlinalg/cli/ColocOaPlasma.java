/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Table 28 has sparse phenotype labels and two different sets of association columns. */
final class ColocOaPlasma {
    private ColocOaPlasma() {}
    static final String SHA256="57a57ed7dad78efd60f002868f2b97a035bc10c546effe91ab4554c350761713";
    private static final List<String> HEADER=List.of("OA phenotype","Locus_id","OA variant","pos_build38",
            "EA/NEA","OR_OA","P_OA","effect pQTL","P_pQTL","Protein","Olink_id","pQTL variant",
            "EA/NEA","OR_OA","P_OA","effect pQTL","P_pQTL","PP3","PP4","r2","Signal Identifier");
    private static final String COLUMNS="ROW\tPHENOTYPE\tLOCUS\tOA_SNP\tPOS38\tOA_ALLELES\tOA_OR\tOA_P\t"+
            "OA_PQTL_EFFECT\tOA_PQTL_P\tPROTEIN\tOLINK\tPQTL_SNP\tPQTL_ALLELES\tPQTL_OA_OR\tPQTL_OA_P\t"+
            "PQTL_EFFECT\tPQTL_P\tPP3\tPP4\tR2\tSIGNAL\n";

    static List<String> decode(int row,List<String> values,String previous) throws IOException {
        if (values.size()<21 || values.stream().skip(21).anyMatch(s->!s.isEmpty()))
            throw new IOException("Check Table 28 columns A to U on row "+row);
        var fields=new ArrayList<>(values.subList(0,21));
        if (fields.get(0).isEmpty()) fields.set(0,previous);
        for (String field:fields)
            if (field.isBlank() || field.codePoints().anyMatch(Character::isISOControl))
                throw new IOException("Missing or invalid Table 28 value on row "+row);
        String[] parts=fields.get(20).split("_",-1);
        if (parts.length!=5 || !parts[0].startsWith("Signal."+fields.get(1)+".")
                || !parts[1].equals(fields.get(0)))
            throw new IOException("Check Table 28 phenotype, locus and signal on row "+row);
        return List.copyOf(fields);
    }

    static List<ColocReported.Pair> write(DeepRipeWorkbook book,Path dir,Map<String,Object> m) throws IOException {
        List<ColocReported.Pair> rows=new ArrayList<>();
        var proteins=new LinkedHashSet<String>();
        var loci=new LinkedHashSet<String>();
        var counts=new LinkedHashMap<String,Integer>();
        try (var source=Files.newBufferedWriter(dir.resolve("source.tsv"))) {
            source.write(COLUMNS);
            book.rows("ST28",new DeepRipeWorkbook.Rows() {
                String phenotype="";
                boolean header;
                public void accept(int number,List<String> values) throws IOException {
                    if (number==4) {
                        if (values.size()<HEADER.size() || !HEADER.equals(values.subList(0,HEADER.size())))
                            throw new IOException("Check the original Table 28 headers");
                        header=true;
                        return;
                    }
                    if (number<5 || number>24) return;
                    if (!header || number!=rows.size()+5) throw new IOException("Incomplete Table 28");
                    var v=decode(number,values,phenotype);
                    phenotype=v.get(0);
                    counts.merge(phenotype,1,Integer::sum);
                    proteins.add(v.get(9));
                    loci.add(v.get(1));
                    rows.add(new ColocReported.Pair("ST28:"+number,v.get(20),v.get(17),v.get(18)));
                    source.write(number+"\t"+String.join("\t",v)+"\n");
                }
            });
        }
        if (rows.size()!=20) throw new IOException("Expected all 20 plasma comparisons in Table 28");
        m.put("plasma_proteins",List.copyOf(proteins));
        m.put("plasma_loci",loci.size());
        m.put("plasma_phenotypes",counts);
        m.put("plasma_rule","No quantitative threshold identified in the plasma methods");
        return List.copyOf(rows);
    }
}
