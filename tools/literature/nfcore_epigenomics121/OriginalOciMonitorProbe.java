package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/** Run two genuine plotting and R worker tasks under the same monitor used by the scientific adapter. */
public final class OriginalOciMonitorProbe {
    public static void main(String[] args) throws Exception {
        Path launcher = Path.of(args[0]).toAbsolutePath();
        Path root = Path.of(args[1]).toAbsolutePath();
        Files.createDirectory(root);
        var limits = new NextflowProcess.Limits(180000, 68719476736L, 300, 536870912, 4096,
                2147483648L, 100000, 512, 4096, 8589934592L, 100);
        var environment = Map.of("PATH", "/usr/bin:/bin", "LANG", "C.UTF-8", "LC_ALL", "C.UTF-8", "TZ", "UTC");
        String script = "cl <- parallel::makeCluster(2L); "
                + "stopifnot(all(unlist(parallel::clusterCall(cl, function() 9L)) == 9L)); "
                + "png('worker-plot.png'); plot(1:5); dev.off(); "
                + "Sys.sleep(2); parallel::stopCluster(cl); cat('COMPLETE')";
        var command = List.of(launcher.toString(), "Rscript", "-e", script);
        var pool = Executors.newFixedThreadPool(2);
        try {
            List<Future<NextflowProcess.Result>> jobs = new ArrayList<>();
            for (int index = 0; index < 2; index++) {
                Path work = root.resolve("run" + index);
                jobs.add(pool.submit(() -> NextflowProcess.executeOwned(command, environment, work, root,
                        limits, () -> {}, () -> {})));
            }
            for (var job : jobs) {
                var result = job.get();
                long png = Files.size(result.work().resolve("worker-plot.png"));
                if (result.exitCode() != 0 || !result.ownedLiveAfterCleanup().isEmpty()
                        || png < 100 || !Files.readString(result.stdout()).contains("COMPLETE")) {
                    throw new IllegalStateException("Incomplete original R run");
                }
                System.out.printf("%d: %d processes, %d PNG bytes, %d remaining workers%n",
                        result.exitCode(), result.peakProcesses(), png, result.ownedLiveAfterCleanup().size());
            }
        } finally {
            pool.shutdownNow();
        }
    }
}
