/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GsaMixerCliTest {
    @TempDir Path temp;
    private static final String BASE = """
            {"analysis":"plsa","options":{"gsa_base":true,"gsa_full":false,"chr2use":[21],"num_snp":2,"num_tag":2,"sum_weights":1,"totalhet":0.65,"trait1_nval":503},
            "params":{"type":"AnnotUnivariateParams","sig2_zeroA":1,"sig2_zeroL":0,"s":-0.25,"l":-0.25,"p_gene":1,"p_annot":1,"sig2_gene":[0,0.1],"genenames":["base","coding_genes"],"sig2_annot":[0.01],"annonames":["base"]}}
            """;
    private static final String HEADER="h2\tse_h2\th2_base\tenrich\tse_enrich\tsnps\tGO\tNGENES\tloglike_diff\tloglike_df\tloglike_aic\n";
    private static final String SETS=HEADER+"0.1\t0.01\t0.1\t1\t0.1\t15\tbase\t\t\t\t\n"+
            "0.1\t0.01\t0.1\t1\t0.1\t14\tcoding_genes\t4\t3\t4\t-2\n"+
            "0.04\t0.005\t0.02\t2\t0.25\t2.2\tGOBP_X\t2\t4\t3\t2\n";
    @Test void normalEntryPointDescribesOriginalAndNativeOperations() {
        var buffer=new ByteArrayOutputStream(); var out=new PrintStream(buffer);
        assertEquals(0,GsaMixerCli.run(new String[]{"--help"},out,out));
        for (String op:List.of("prepare-ld","split","baseline","full","magma","partition","report","select"))
            assertTrue(buffer.toString().contains("gsa-mixer "+op),op);
    }
    @Test void missingInputsAreSkippedAndPriorResultsPreserved() throws IOException {
        var buffer=new ByteArrayOutputStream(); var out=new PrintStream(buffer);
        Path target=temp.resolve("run");
        var args=new String[]{"split","--trait1-file",temp.resolve("missing.gwas").toString(),"--out",target.toString()};
        assertEquals(3,GsaMixerCli.run(args,out,out));
        String original=Files.readString(target.resolve("WARNINGS.md"));
        assertTrue(original.contains("SKIP3") && original.contains("missing.gwas"));
        assertFalse(Files.exists(target.resolve("results.tsv")));
        assertEquals(2,GsaMixerCli.run(args,out,out));
        assertEquals(original,Files.readString(target.resolve("WARNINGS.md")));
    }
    @Test void modelRequiresActualFitAndMatchingChromosomeOrder() throws IOException {
        Path p=Files.writeString(temp.resolve("model.json"),BASE);
        assertEquals("plsa",GsaMixerOriginalResults.model(p,"baseline",List.of(21)).get("analysis").getAsString());
        assertThrows(IOException.class,()->GsaMixerOriginalResults.model(p,"full",List.of(21)));
        assertThrows(IOException.class,()->GsaMixerOriginalResults.model(p,"baseline",List.of(22)));
        Files.writeString(p,BASE.replace("\"sum_weights\":1","\"sum_weights\":0"));
        assertThrows(IOException.class,()->GsaMixerOriginalResults.model(p,"baseline",List.of(21)));
    }
    @Test void referenceEnrichmentAndAicCheckedWhileUndefinedReferenceStatsRetained() throws IOException {
        Path table=Files.writeString(temp.resolve("enrichment.tsv"),SETS);
        var details=new LinkedHashMap<String,Object>(); var warnings=new ArrayList<String>();
        GsaMixerOriginalResults.enrich(table,"coding_genes",details,warnings);
        assertEquals(3,details.get("original_gene_set_rows"));
        assertEquals(1L,details.get("finite_nonreference_enrichment_and_aic"));
        assertFalse(warnings.isEmpty());
        for (String bad:List.of(SETS.replace("GOBP_X","coding_genes"),SETS.replace("4\t3\t2\n","4\t3\t6\n"),SETS.replace("0.1\t1\t0.1\t14","0.1\t2\t0.1\t14"))) {
            Files.writeString(table,bad);
            assertThrows(IOException.class,()->GsaMixerOriginalResults.enrich(table,"coding_genes",details,warnings));
        }
    }
    @Test void completeTagReferenceRequiresOriginalHeaderAndPayload() throws IOException {
        byte[] packed=new byte[96]; ByteBuffer header=ByteBuffer.wrap(packed).order(ByteOrder.nativeOrder());
        header.putInt(3).putInt(3).putLong(3);
        Path p=Files.write(temp.resolve("reference.bin"),packed);
        assertEquals(3,GsaMixerOriginalResults.packedSnps(p));
        header.putInt(4,2); Files.write(p,packed);
        assertThrows(IOException.class,()->GsaMixerOriginalResults.packedSnps(p));
        Files.write(p,new byte[2]); assertThrows(IOException.class,()->GsaMixerOriginalResults.packedSnps(p));
    }
    @Test void fullRequiresCompanionBaselineAndPassesBothSchedulesAndTestSets() throws IOException {
        var opts=new LinkedHashMap<String,String>();
        Path source=Files.writeString(temp.resolve("source"),"input\n");
        for (String k:List.of("trait1-file","bim-file","loadlib-file","annot-file","go-file","go-file-test","annot-file-test")) opts.put(k,source.toString());
        opts.put("load-params-file",Files.writeString(temp.resolve("model.json"),BASE).toString());
        opts.put("chr2use","21");opts.put("seed","123");opts.put("adam-epoch","3,3");opts.put("adam-step","0.064,0.032"); opts.put("exclude-ranges","MHC,chr21:20-21MB");
        assertThrows(java.nio.file.NoSuchFileException.class,()->GsaMixerOriginalInputs.plan("full",opts,new LinkedHashMap<>()));
        Files.writeString(temp.resolve("model.snps.csv"),"chrnumvec\th2vec\tsig2beta\tmafvec\n21\t0.1\t0.2\t0.3\n21\t0.02\t0.04\t0.2\n");
        var cmd=GsaMixerOriginalInputs.plan("full",opts,new LinkedHashMap<>()).arguments();
        assertTrue(cmd.containsAll(List.of("--gsa-full","--annot-file-test","0.064","0.032","MHC","chr21:20-21MB","--load-params-file")));
        opts.put("adam-epoch","3"); assertThrows(IOException.class,()->GsaMixerOriginalInputs.plan("full",opts,new LinkedHashMap<>()));
        opts.put("chr2use","1-2147483647"); assertThrows(IOException.class,()->GsaMixerOriginalInputs.plan("full",opts,new LinkedHashMap<>()));
    }
    @Test void magmaPreservesFullNamesAndRejectsInvalidProbabilities() throws IOException {
        var dir=Files.createDirectory(temp.resolve("original"));
        Files.writeString(dir.resolve("magma.step2.genes.out"),"GENE NSNPS P\nGENE1 6 0.1\n");
        Path sets=Files.writeString(dir.resolve("magma.gsa.out"),"# TOTAL_GENES = 2\nVARIABLE TYPE NGENES BETA SE P FULL_NAME\nLONG... SET 2 -0.4 0.1 0.9 LONG_GOBP_NAME\n");
        var evidence=new LinkedHashMap<String,Object>();
        GsaMixerOriginalResults.magma(temp,evidence);
        assertEquals(1,evidence.get("magma_set_tests"));
        assertTrue(Files.readString(temp.resolve("results.tsv")).contains("LONG...\tSET\t2\t-0.4\t0.1\t0.9\tLONG_GOBP_NAME"));
        Files.writeString(sets,Files.readString(sets).replace("0.9","9.0"));
        assertThrows(IOException.class,()->GsaMixerOriginalResults.magma(temp,evidence));
    }
}
