package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class DepictToolsCliTest {
    @TempDir Path temp;

    @Test void validatesPreparedRowsAndCompressedBackgrounds() throws Exception {
        String header="snp_id\tchr\tlocus_start\tlocus_end\tgwas_pvalue\tnearest_gene\tgenes_in_locus\n";
        String row="rs1\t1\t12\t28\t  8.9e-10\tENSG1\t\n";
        Path table=temp.resolve("loci"), gz=temp.resolve("permutation1.txt.gz");
        Files.writeString(table,header+row);
        try (var out=new GZIPOutputStream(Files.newOutputStream(gz))) { out.write(Files.readAllBytes(table)); }
        assertEquals(1,DepictEnrichment.loci(table,false));
        assertEquals(1,DepictEnrichment.loci(gz,true));
        Files.writeString(table,header+row.replace("8.9e-10","NaN"));
        assertThrows(IOException.class,()->DepictEnrichment.loci(table,false));
    }

    @Test void zeroExitOrTruncatedLogCannotQualifyAFit() throws Exception {
        Path out=temp.resolve("stdout"),err=temp.resolve("stderr");
        Files.createFile(err);
        var log=new StringBuilder("Total number of permuted loci in all available permutation files:\t24255\n");
        for (int n=1;n<=49;n++) log.append("Running repetition:\t").append(n).append('\n');
        Files.writeString(out,log);
        assertThrows(IOException.class,()->DepictEnrichment.checkWorker(out,err));
        Files.writeString(out,log+"Running repetition:\t50\n");
        DepictEnrichment.checkWorker(out,err);
        Files.writeString(err,"java.io.IOException: partial worker output");
        assertThrows(IOException.class,()->DepictEnrichment.checkWorker(out,err));
    }

    @Test void missingProviderSkipsAndExistingOutputIsPreserved() throws Exception {
        var captured=new ByteArrayOutputStream();
        Path result=temp.resolve("new");
        String[] args={"--tissues",temp.resolve("missing").toString(),temp.resolve("loci").toString(),
                       temp.resolve("background").toString(),"1",result.toString()};
        try (var out=new PrintStream(captured)) {
            assertEquals(3,DepictToolsCli.run(args,out,out));
            String first=Files.readString(result.resolve("FAILURE.json"));
            assertTrue(captured.toString().contains("SKIP3"));
            assertFalse(Files.exists(result.resolve("COMPLETED.json")));
            assertEquals(2,DepictToolsCli.run(args,out,out));
            assertEquals(first,Files.readString(result.resolve("FAILURE.json")));
        }
    }
}
