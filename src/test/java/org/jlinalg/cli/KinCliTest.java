/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class KinCliTest {
    @TempDir Path tmp;

    @Test void contaminationAndRohHaveOriginalScopes() {
        var args=new HashMap<>(Map.of("bam-dir","bams","bed","sites","targets","samples","contamination","0"));
        assertDoesNotThrow(()->KinCli.validate("prepare",args));
        args.put("estimates","table"); assertThrows(IllegalArgumentException.class,()->KinCli.validate("prepare",args));
        args.put("contamination","0.23"); assertDoesNotThrow(()->KinCli.validate("prepare",args));
        args.put("contamination","1"); assertThrows(IllegalArgumentException.class,()->KinCli.validate("prepare",args));
        args.put("divergence-vcf","panel.vcf.gz"); args.put("target-id","a"); args.put("contaminant-id","b");
        assertDoesNotThrow(()->KinCli.validate("prepare",args));
        args.put("roh","2"); assertThrows(IllegalArgumentException.class,()->KinCli.validate("prepare",args));
    }
    @Test void windowAndDiversityOptionsDoNotSilentlyChangeRequestedAnalysis() {
        var prep=new HashMap<>(Map.of("bam-dir","bams","bed","sites","targets","samples","contamination","0"));
        for(String bp:List.of("1000000","10000000")) { prep.put("interval",bp); KinCli.validate("prepare",prep); }
        prep.put("interval","2000000"); assertThrows(IllegalArgumentException.class,()->KinCli.validate("prepare",prep));
        KinCli.validate("infer",Map.of("input","prepared","threshold","0","p0","0.001","cores","1"));
        for(String p:List.of("0","nan","-9","1.2"))
            assertThrows(IllegalArgumentException.class,()->KinCli.validate("infer",Map.of("input","prepared","p0",p)));
    }
    @Test void missingRuntimeAndNoClobberHaveVisibleActions() throws Exception {
        Path destination=tmp.resolve("run");
        String[] args={"infer","--input",tmp.toString(),"--python",tmp.resolve("missing-python").toString(),"--out",destination.toString()};
        var errors=new ByteArrayOutputStream(); var log=new PrintStream(errors);
        assertEquals(3,KinCli.run(args,log,log));
        String first=Files.readString(destination.resolve("WARNINGS.md"));
        assertTrue(first.contains("SKIP3")); assertTrue(first.contains("--python")); assertFalse(Files.exists(destination.resolve("results")));
        assertFalse(Files.exists(destination.resolve("work")));
        assertEquals(2,KinCli.run(args,log,log)); assertEquals(first,Files.readString(destination.resolve("WARNINGS.md")));
        Path invalid=tmp.resolve("bad");
        assertEquals(2,KinCli.run(new String[]{"prepare","--bam-dir","x","--targets","t","--bed","b","--contamination","1","--out",invalid.toString()},log,log));
        assertTrue(Files.readString(invalid.resolve("WARNINGS.md")).contains("--estimates"));
        assertFalse(Files.exists(invalid.resolve("results")));
    }
    @Test void packagedDriverSelectsOnlyConsumedInputsAndKeepsPairSentinels() throws Exception {
        List<String> python=python();
        assumeTrue(python!=null,"Python 3 is required for the driver-level input and sentinel regression");
        Path driver=tmp.resolve("kin_driver.py");
        try (var stream=KinCli.class.getResourceAsStream("/org/jlinalg/omics/kin/kin_driver.py")) {
            assertNotNull(stream); Files.copy(stream,driver);
        }
        Path script=tmp.resolve("check.py");
        Files.writeString(script,"""
            from pathlib import Path
            import csv,itertools,sys
            import kin_driver as k
            root=Path.cwd()
            (root/'target_samples.txt').write_text('A\\nB\\nC\\n')
            (root/'interval.txt').write_text('10000000')
            (root/'input_total_hmm.csv').write_text('1,0,0\\n'*10+'1,1,0\\n')
            selected, names, args, state=k.infer_inputs({'input':str(root),'p0':'0.01'})
            assert names==['A','B','C'] and state[1]==[11,1,0]
            assert 'hmm_parameters/p_0.txt' not in selected and 'input_hbd_hmm_diffs.csv' not in selected
            assert 'roh:hbd_results/pw_A.csv' in selected and 'roh:hbd_results/pw_B.csv' in selected
            assert 'roh:hbd_results/pw_C.csv' not in selected
            (root/'input_total_hmm.csv').write_text('1,1,1\\n'*10)
            selected,names,args,state=k.infer_inputs({'input':str(root)})
            assert 'hmm_parameters/p_0.txt' in selected and 'input_hbd_hmm_total.csv' not in selected
            result=root/'results'; result.mkdir()
            pairs=['_._'.join(p) for p in itertools.combinations(names,2)]
            (result/'KIN_results.csv').write_text('Pair\\tRelatedness\\tLog Likelihood Ratio\\tk0\\tk1\\tk2\\n'+''.join(p+'\\tUnrelated\\t\\t\\t\\t\\n' for p in pairs))
            for f in ('IBDadded.csv','relatable_allLikelihoods_fil0.csv'): (result/f).write_text('table\\n')
            (result/'likfiles').mkdir()
            for p in pairs:
                (result/'likfiles'/(p+'.csv')).write_text('-inf\\n'*10)
                for folder in ('resfiles','gammafiles'):
                    d=result/folder/('pw_'+p);d.mkdir(parents=True)
                    for model in k.MODELS:(d/('rel_'+model+'.csv')).write_text('-9\\n')
            warnings=[]; audit=k.infer_audit(result,state,root,warnings)
            assert audit['insufficient_overlap_pairs']==3 and '-Inf' in warnings[0]
            assert len(list(csv.DictReader((root/'pair-status.tsv').open(),delimiter='\\t')))==3
            (result/'likfiles'/(pairs[0]+'.csv')).write_text('0\\n'*10)
            try: k.infer_audit(result,state,root,[])
            except ValueError as e: assert 'Unexpected likelihoods' in str(e)
            else: raise AssertionError('Invalid sentinel accepted')
            """);
        var command=new ArrayList<>(python); command.addAll(List.of("-B",script.toString()));
        Process child=new ProcessBuilder(command).directory(tmp.toFile()).redirectErrorStream(true).start();
        String output=new String(child.getInputStream().readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
        assertEquals(0,child.waitFor(),output);
    }
    private static List<String> python() throws InterruptedException {
        for (List<String> candidate:List.of(List.of("py","-3"),List.of("python3"),List.of("python"))) {
            var command=new ArrayList<>(candidate); command.addAll(List.of("-c","import sys;sys.exit(sys.version_info < (3,8))"));
            try {
                Process p=new ProcessBuilder(command).redirectOutput(ProcessBuilder.Redirect.DISCARD).redirectError(ProcessBuilder.Redirect.DISCARD).start();
                if(p.waitFor()==0) return candidate;
            } catch(IOException ignored) { }
        }
        return null;
    }
}
