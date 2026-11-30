/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Test-only driver. No imputation is performed or qualified by this probe. */
public final class GlimpseRuntimeProbe {
    private GlimpseRuntimeProbe() { }
    public static void main(String[] args) {
        Path output=null;
        try {
            if(args.length!=4)throw new IOException("Require binding, edition, NEW output and verify|help");
            Path binding=Path.of(args[0]);String edition=args[1],operation=args[3];
            if(!Set.of("verify","help","late-extra").contains(operation))throw new IOException("Only prerequisite/diagnostic controls");
            output=Files.createDirectory(Path.of(args[2]));
            var bound=GlimpseRuntime.open(binding,edition,()->{});
            if(operation.equals("late-extra"))
                Files.writeString(bound.root().resolve("controlled-late-addition.txt"),"Negative control only; never executed\n",StandardOpenOption.CREATE_NEW);
            List<Object> probes=new ArrayList<>();
            if(operation.equals("help")) {
                Path home=Files.createDirectory(output.resolve("home"));
                Map<String,String> environment=Map.of("PATH","/usr/bin:/bin","HOME",home.toString(),
                        "LANG","C.UTF-8","LC_ALL","C.UTF-8","TZ","UTC");
                for(String role:new TreeSet<>(bound.executables().keySet())) {
                    Path process=output.resolve("help-"+role);
                    var result=NextflowProcess.executeOwned(bound.command(role,"--help"),environment,process,
                            output,NextflowProcess.Limits.health(),()->bound.verify(()->{}),()->{});
                    String text=utf8(bytes(result.stdout(),1000000))+utf8(bytes(result.stderr(),1000000));
                    // Original1.1.1 snparray prints no GLIMPSE banner. Binary
                    // identity is checked independently; never invent one.
                    if(!text.contains("--help")||!text.contains("--output"))throw new IOException("Incomplete original help payload: "+role);
                    probes.add(Map.of("role",role,"exit_code",result.exitCode(),"diagnostic_only",true,
                            "stdout",pin(result.stdout(),1000000,()->{}),"stderr",pin(result.stderr(),1000000,()->{})));
                }
                Path process=output.resolve("known-zero-exit-parser-error");
                var result=NextflowProcess.executeOwned(bound.command("phase","--OmicsMatic-intentionally-invalid-option"),
                        environment,process,output,NextflowProcess.Limits.health(),()->bound.verify(()->{}),()->{});
                String text=utf8(bytes(result.stdout(),1000000))+utf8(bytes(result.stderr(),1000000));
                if(!text.contains("Error parsing command line arguments"))throw new IOException("Original zero-exit parse-error behavior differs");
                probes.add(Map.of("role","phase","exit_code",result.exitCode(),"case","original-invalid-option-exits-zero",
                        "diagnostic_only",true,"scientific_result",false));
            }
            bound.verify(()->{});
            writeJson(output.resolve("COMPLETED.json"),Map.of("status","PASS_ORIGINAL_GLIMPSE_PREREQUISITES_ONLY",
                    "edition",edition,"executables",bound.executables().keySet(),"probes",probes,
                    "imputation_performed",false,"imputation_adapter_qualified",false,"catalog_credit",0));
            System.out.println("PASS ORIGINAL GLIMPSE PREREQUISITES ONLY; no imputation or catalog credit");
        } catch(Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable?3:2;
            if(output!=null)try {
                writeJson(output.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2",
                        "cause",failure.toString(),"complete_runtime",false,"imputation_performed",false));
            } catch(IOException report) { failure.addSuppressed(report); }
            System.err.println((code==3?"SKIP3 - DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+failure);
            System.exit(code);
        }
    }
}
