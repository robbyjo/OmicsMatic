/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Arrays;
import java.util.Set;

final class DestructCli {
    private DestructCli() { }
    static int run(String[] raw,PrintStream out,PrintStream err) {
        String[] args=Arrays.stream(raw).filter(s->!s.equals("--no-config")&&!s.equals("--no-log")).toArray(String[]::new);
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.println("""
                    destruct call            Call breakpoints jointly from aligned libraries with upstream DeStruct
                    destruct review          Review population-specific calls and supporting fragments or cells
                    destruct region-summary  Summarize reviewed breakpoints in targeted amplicons and fragile regions
                    Use destruct OPERATION --help for inputs and outputs.""");
            return 0;
        }
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        return switch(args[0]) {
            case "call" -> DestructCall.run(tail,out,err);
            case "review" -> DestructReview.run(tail,out,err);
            case "region-summary" -> DestructRegions.run(tail,out,err);
            default -> { err.println("FAIL2. Unknown DeStruct operation "+args[0]+". See destruct --help.");yield 2; }
        };
    }
}
