/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.xwas.LdscGeneticCorrelation;
import org.jlinalg.cli.LdscBatchPlan.Pair;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Keep unreportable raw fits out of the admitted results table. */
final class LdscBatchReport {
    private final BufferedWriter pairs, admitted, diagnostics, deletes;
    private final List<String> warnings;
    private static final List<String> COUNTS = List.of("missing_both","missing_left","missing_right","invalid",
            "ambiguous","mismatch","reference_mismatch","chi_square_excluded",
            "matched","swapped","complement","swapped_complement");
    int ok, skipped, failed;

    LdscBatchReport(BufferedWriter pairs, BufferedWriter admitted, BufferedWriter diagnostics,
                    BufferedWriter deletes, List<String> warnings) throws IOException {
        this.pairs = pairs;
        this.admitted = admitted;
        this.diagnostics = diagnostics;
        this.deletes = deletes;
        this.warnings = warnings;
        pairs.write("trait1\ttrait2\tstatus\tpair\treason\th2_intercept1\th2_intercept2\tgcov_intercept\ttwo_step"
                + "\toutside_left\toutside_right\tn_snps\tn_blocks\taligned_sha256\t" + String.join("\t",COUNTS) + "\n");
        admitted.write("trait1\ttrait2\trg\tse\tz\tp\tlog_p\tn_snps\tpair\n");
        diagnostics.write("trait1\ttrait2\tpair\tstatus\tmodel_status\traw_rg\traw_se\tbias_corrected_rg"
                + "\th2_1\th2_1_se\th2_2\th2_2_se\tgcov\tgcov_se\tintercept1\tintercept1_se"
                + "\tintercept2\tintercept2_se\tgcov_intercept\tgcov_intercept_se\tnegative_deletes1\tnegative_deletes2\traw_z\traw_p\traw_log_p\n");
        deletes.write("pair\tblock\th2_1_begin\th2_1_end\th2_2_begin\th2_2_end\tgcov_begin\tgcov_end"
                + "\th2_1_delete\th2_2_delete\tgcov_delete\trg_delete\n");
    }

    static BufferedWriter audit(Path dir,int index) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(
                Files.newOutputStream(dir.resolve("variants-" + index + ".tsv.gz"),StandardOpenOption.CREATE_NEW)),UTF_8));
    }

    private static String setting(Double x) { return x == null ? "free" : x.toString(); }
    private static void row(BufferedWriter out,Object... fields) throws IOException {
        for (int i=0; i<fields.length; i++) {
            if (i>0) out.write('\t');
            out.write(fields[i] == null ? "NA" : fields[i].toString());
        }
        out.write('\n');
    }

    void pair(int index, Pair p, Integer outsideLeft, Integer outsideRight, LdscBatchJoin.Result data,
              Integer blocks, LdscGeneticCorrelation.Result fit, String status, String reason) throws IOException {
        String tag = p.left() + " / " + p.right();
        if (status.equals("OK")) ok++;
        else {
            if (status.equals("SKIP3")) skipped++;
            else failed++;
            warnings.add(status + " " + tag + ". " + reason);
        }
        var fields = new ArrayList<Object>();
        Collections.addAll(fields,p.left(),p.right(),status,index,reason,setting(p.h1()),setting(p.h2()),
                setting(p.covariance()),p.step()==null ? "off" : p.step(),outsideLeft,outsideRight,
                data==null ? null : data.z1().length,blocks,data==null ? null : data.alignedSha256());
        for (String key : COUNTS) fields.add(data==null ? null : Objects.requireNonNull(data.counts().get(key)));
        row(pairs,fields.toArray());
        if (fit==null) return;
        var a=fit.trait1();
        var b=fit.trait2();
        var c=fit.geneticCovariance();
        row(diagnostics,p.left(),p.right(),index,status,fit.correlationStatus(),fit.correlation(),
                fit.correlationStandardError(),fit.biasCorrectedCorrelation(),a.h2(),a.h2StandardError(),
                b.h2(),b.h2StandardError(),c.covariance(),c.standardError(),a.intercept(),a.interceptStandardError(),
                b.intercept(),b.interceptStandardError(),c.intercept(),c.interceptStandardError(),
                fit.negativeTrait1Deletes(),fit.negativeTrait2Deletes(),
                fit.correlationTest()==null ? null : fit.correlationTest().z(),
                fit.correlationTest()==null ? null : fit.correlationTest().p(),
                fit.correlationTest()==null ? null : fit.correlationTest().logP());
        if (status.equals("OK")) {
            var test=fit.correlationTest();
            row(admitted,p.left(),p.right(),fit.correlation(),fit.correlationStandardError(),test.z(),
                    test.p(),test.logP(),data.z1().length,index);
            if (test.p()==0) warnings.add(tag + ". P reached numeric zero. Consult log_p and z.");
            if (Math.abs(fit.correlation())>1)
                warnings.add(tag + ". Retained raw |rg| above one. Check heritability estimates and LD reference.");
        }
        if (fit.negativeTrait1Deletes()+fit.negativeTrait2Deletes()>0)
            warnings.add(tag + ". Negative delete-block heritability. Inspect deletes.tsv and model_status.");
        if (a.h2()>1 || b.h2()>1)
            warnings.add(tag + ". An observed-scale heritability exceeds one. Check M and the reference panel.");
        int[] x=a.fullSeparators(), y=b.fullSeparators(), z=c.fullSeparators();
        double[][] u=a.deleteValues(), v=b.deleteValues(), w=c.deleteValues();
        double[] r=fit.deleteRatios();
        if (!Arrays.equals(x,y) || !Arrays.equals(x,z))
            warnings.add(tag + ". Two-step block boundaries differ. Deletes are paired by block number.");
        for (int i=0; i<blocks; i++)
            row(deletes,index,i+1,x[i],x[i+1],y[i],y[i+1],z[i],z[i+1],u[i][0],v[i][0],w[i][0],
                    r.length==0 ? null : r[i]);
    }
}
