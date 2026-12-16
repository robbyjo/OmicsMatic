/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.util.Set;

final class GeomxCli {
    private GeomxCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(GeomxQ3.HELP);out.print(GeoMxPatientContrast.HELP);out.print(GeomxOriginal.HELP);
            return 0;
        }
        return switch(args[0]) {
            case "q3" -> GeomxQ3.run(args,out,err);
            case "patient-contrast" -> GeoMxPatientContrast.run(args,out,err);
            case "q3-original","mixed-original" -> GeomxOriginal.run(args,out,err);
            default -> {err.println("FAIL2. Unknown geomxtools operation. See geomxtools --help.");yield 2;}
        };
    }
}
