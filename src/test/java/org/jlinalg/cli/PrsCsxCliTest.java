package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import static org.junit.jupiter.api.Assertions.*;

class PrsCsxCliTest {
    @TempDir Path tmp;
    @Test void calibrationFreezesScalingAndRejectsTrainingOverlap()throws Exception{
        Path train=tmp.resolve("train"),scale=tmp.resolve("reference"),apply=tmp.resolve("validation"),out=tmp.resolve("out");
        Files.writeString(train,"sample\tphenotype\tp/EUR\tp/AFR\na\t1\t0\t0\nb\t3\t1\t0\nc\t-2\t0\t1\nd\t0\t1\t1\n");
        Files.writeString(scale,"sample\tp/EUR\tp/AFR\na\t0\t0\nb\t1\t0\nc\t0\t1\nd\t1\t1\n");
        Files.writeString(apply,"sample\tp/EUR\tp/AFR\ne\t3\t2\n");
        String[] argv={"combine","--train",train.toString(),"--scale-from",scale.toString(),"--apply",apply.toString(),"--out",out.toString()};
        assertEquals(0,PrsCsxCli.run(argv,System.out,System.err));
        String[] result=Files.readAllLines(out.resolve("scores.tsv")).get(1).split("\t");
        assertEquals("e",result[0]); assertEquals(1.,Double.parseDouble(result[2]),1e-12);
        Files.writeString(apply,"sample\tp/EUR\tp/AFR\na\t3\t2\n");argv[8]=tmp.resolve("overlap").toString();
        assertEquals(2,PrsCsxCli.run(argv,System.out,System.err)); assertFalse(Files.exists(Path.of(argv[8])));
    }

    @Test void missingRuntimeProducesActionableSkip()throws Exception {
        Path out=tmp.resolve("skipped");
        String[] argv={"fit","--home",tmp.resolve("uninstalled").toString(),"--profile","v1.1.0","--manifest","s.tsv",
            "--bim","target.bim","--ref","panels","--chrom","22","--phi","auto","--out",out.toString()};
        assertEquals(3,PrsCsxCli.run(argv,System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_prscsx.py"));
        assertFalse(Files.exists(out.resolve("weights")));
    }
}
