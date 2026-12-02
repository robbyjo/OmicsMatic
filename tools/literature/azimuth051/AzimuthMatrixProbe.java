/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.nio.file.Path;

/** Development-only direct table audit; never executes R or admits a workflow. */
public final class AzimuthMatrixProbe {
    public static void main(String[] args) {
        try {
            if(args.length!=1)throw new IllegalArgumentException("One complete exported-table root required");
            System.out.println(NextflowJson.json(AzimuthMatrixAudit.audit(Path.of(args[0]).toRealPath())));
        }catch(Exception|LinkageError|OutOfMemoryError error) {
            System.err.println("FAIL2_DIAGNOSTIC_TABLE_AUDIT_ONLY: "+error);System.exit(2);
        }
    }
}
