// Mede a banda de memória de um nó, no estilo do STREAM.
//
// Cada processo MPI cria três vetores de doubles bem maiores que a cache L3 e mede
// duas operações:
//   cópia : c[i] = a[i]            (lê 1 vetor, escreve 1)
//   triad : a[i] = b[i] + s * c[i] (lê 2 vetores, escreve 1)
// Todos os processos começam juntos (MPI_Barrier), e o tempo de cada medida é o do
// processo mais lento. A banda total é a soma dos bytes de todos os processos dividida
// por esse tempo. Cada medida se repete várias vezes, a primeira serve de aquecimento,
// e vale o menor tempo das restantes.
//
// Os bytes seguem a contagem do STREAM: 16 por elemento na cópia e 24 na triad, sem
// contar a leitura extra que a escrita provoca na cache. O número absoluto fica abaixo
// do tráfego real, mas a comparação entre nós é justa, porque é o mesmo programa.
//
// Cada processo inicializa os próprios vetores depois de ligado ao núcleo, então a
// memória fica no soquete dele (política de primeiro toque do Linux).
//
// Uso: mpirun -np P ./memoria [elementos por vetor] [repetições]
//      (padrão: 20 000 000 elementos, 160 MB por vetor; 10 repetições)

#define OMPI_SKIP_MPICXX 1
#define MPICH_SKIP_MPICXX 1
#include <mpi.h>
#include <sched.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

static int readIntFile(const std::string& path) {
    std::ifstream f(path);
    int v = -1;
    if (f) f >> v;
    return v;
}

struct RankInfo {
    double copia;   // GB/s deste processo sozinho (no seu melhor tempo)
    double triad;
    int cpu;
    int socket;
    char host[64];
};

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    const long n = (argc > 1) ? std::atol(argv[1]) : 20000000L;
    const int reps = (argc > 2) ? std::atoi(argv[2]) : 10;
    if (n < 1000 || reps < 2) {
        if (rank == 0) std::fprintf(stderr, "Uso: memoria [elementos >= 1000] [repetições >= 2]\n");
        MPI_Finalize();
        return 1;
    }

    std::vector<double> a(n, 1.0), b(n, 2.0), c(n, 0.0);
    const double s = 3.0;

    double bestCopy = 1e300, bestTriad = 1e300;          // processo mais lento
    double bestCopyLocal = 1e300, bestTriadLocal = 1e300; // este processo

    for (int r = 0; r < reps; ++r) {
        MPI_Barrier(MPI_COMM_WORLD);
        double t0 = MPI_Wtime();
        for (long i = 0; i < n; ++i) c[i] = a[i];
        double t1 = MPI_Wtime();
        double local = t1 - t0, slowest = 0.0;
        MPI_Allreduce(&local, &slowest, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        if (r > 0) {
            bestCopy = std::min(bestCopy, slowest);
            bestCopyLocal = std::min(bestCopyLocal, local);
        }

        MPI_Barrier(MPI_COMM_WORLD);
        t0 = MPI_Wtime();
        for (long i = 0; i < n; ++i) a[i] = b[i] + s * c[i];
        t1 = MPI_Wtime();
        local = t1 - t0;
        MPI_Allreduce(&local, &slowest, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
        if (r > 0) {
            bestTriad = std::min(bestTriad, slowest);
            bestTriadLocal = std::min(bestTriadLocal, local);
        }
    }

    // Confere o resultado (e impede o compilador de descartar os laços): todos os
    // elementos começam iguais e passam pelas mesmas contas, então devem continuar iguais.
    bool ok = true;
    for (long i = 1; i < n; ++i) {
        if (a[i] != a[0] || c[i] != c[0]) { ok = false; break; }
    }
    int okLocal = ok ? 1 : 0, okAll = 0;
    MPI_Allreduce(&okLocal, &okAll, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);

    const double bytesCopy = 16.0 * n, bytesTriad = 24.0 * n;

    RankInfo me{};
    me.copia = bytesCopy / bestCopyLocal / 1e9;
    me.triad = bytesTriad / bestTriadLocal / 1e9;
    me.cpu = sched_getcpu();
    me.socket = readIntFile("/sys/devices/system/cpu/cpu" + std::to_string(me.cpu) +
                            "/topology/physical_package_id");
    char name[MPI_MAX_PROCESSOR_NAME] = {0};
    int len = 0;
    MPI_Get_processor_name(name, &len);
    std::snprintf(me.host, sizeof(me.host), "%s", name);

    std::vector<RankInfo> all(rank == 0 ? size : 0);
    MPI_Gather(&me, sizeof(RankInfo), MPI_BYTE, all.data(), sizeof(RankInfo), MPI_BYTE, 0,
               MPI_COMM_WORLD);

    if (rank == 0) {
        std::printf("Processos : %d\n", size);
        std::printf("Vetores   : 3 x %ld doubles (%.0f MB cada, %.2f GB por processo)\n", n,
                    8.0 * n / 1e6, 24.0 * n / 1e9);
        std::printf("Conferência: %s\n", okAll ? "ok" : "FALHOU");
        std::printf("PROC %4s %-13s %4s %7s %10s %10s\n", "proc", "nó", "cpu", "soquete",
                    "cópia GB/s", "triad GB/s");
        for (int p = 0; p < size; ++p) {
            std::printf("PROC %4d %-12s %4d %7d %10.2f %10.2f\n", p, all[p].host, all[p].cpu,
                        all[p].socket, all[p].copia, all[p].triad);
        }
        // Processos em cada soquete.
        int s0 = 0, s1 = 0;
        for (int p = 0; p < size; ++p) (all[p].socket == 0 ? s0 : s1)++;
        std::printf("Total     : cópia %.2f GB/s, triad %.2f GB/s\n",
                    bytesCopy * size / bestCopy / 1e9, bytesTriad * size / bestTriad / 1e9);
        std::printf("BANDA host=%s P=%d soquete0=%d soquete1=%d copia_GBps=%.2f triad_GBps=%.2f\n",
                    all[0].host, size, s0, s1, bytesCopy * size / bestCopy / 1e9,
                    bytesTriad * size / bestTriad / 1e9);
    }

    MPI_Finalize();
    return okAll ? 0 : 1;
}
