# Condução de calor 2D em placa composta (Jacobi, sequencial e MPI)

Programa em C++ que resolve a equação de condução de calor 2D em regime permanente numa placa formada por quatro materiais, cada um com uma condutividade térmica diferente. Usa diferenças finitas e o método iterativo de Jacobi. Há uma versão sequencial (`main.cpp`) e uma paralela com MPI no modelo de fases paralelas (`heat_mpi.cpp`).

Baseado em [thermeng/2D-Heat-Conduction-Solver-for-CompositePlate](https://github.com/thermeng/2D-Heat-Conduction-Solver-for-CompositePlate), com a versão sequencial reescrita para ficar mais rápida (ver [Otimizações](#otimizações)).

## O problema

- Placa quadrada de 0,1 m × 0,1 m, dividida em quatro quadrantes com k = 50, 100, 150 e 200 W/m·K.
- **Dirichlet:** temperatura fixa na borda superior (100 °C) e na inferior (200 °C).
- **Neumann:** borda esquerda adiabática (sem fluxo de calor).
- **Robin:** convecção na borda direita (h = 50 W/m²·K, fluido a 50 °C).
- Nas interfaces entre materiais, a condutividade da face é a média harmônica das duas.
- As bordas são tratadas com uma camada de células fantasma em volta da grade N × N.

**Critério de parada:** o laço termina quando a variação média por célula entre duas iterações, `Σ|T_novo − T_antigo| / N²`, fica menor ou igual à tolerância. O `maxIter` é só uma trava de segurança. Se ela for atingida, o programa avisa que não convergiu.

## Compilar e rodar

```bash
make
```

```bash
./heat [N] [tol] [maxIter] [--vtk] [--print]
```

| Argumento | Padrão | Significado |
|---|---|---|
| `N` | 16 | células do interior em cada direção |
| `tol` | 1e-6 | tolerância da variação média |
| `maxIter` | 1e8 | trava de segurança |
| `--vtk` | desligado | escreve `temperatureField.vtk` e `K_conductivity.vtk` (abrem no ParaView) |
| `--print` | desligado | imprime o campo no terminal (só para N pequeno) |

Exemplo de saída (`./heat 256`):

```
N               : 256
Tolerância      : 1e-06
Iterações       : 227713
Resíduo final   : 9.9997...e-07
Soma de T       : 10475084.3...
Convergiu       : sim
Tempo init  (s) : ...
Tempo laço  (s) : ...
Tempo saída (s) : ...
Tempo total (s) : ...
Fração fora do laço: ...
```

O número de iterações e a **soma de T** resumem o resultado. Os tempos vêm separados entre inicialização, laço iterativo e saída. A última linha é a fração do tempo gasta fora do laço.

O número de iterações do Jacobi cresce com N²: cerca de 1,6 mil para N = 16, 66 mil para N = 128 e 228 mil para N = 256.

## Versão paralela (MPI)

```bash
make heat_mpi
```

```bash
mpirun -np 4 ./heat_mpi [N] [tol] [maxIter] [--vtk] [--print] [--por-processo]
```

Os argumentos são os mesmos da versão sequencial, com `N` maior ou igual ao número de processos. Com `--por-processo`, o processo 0 também imprime uma linha `PROC` por processo, com o nó, a CPU, o soquete, o núcleo, as linhas do bloco e o tempo de cada fase. Serve para ver quem é o processo mais lento.

**Divisão dos dados:** cada processo fica com um bloco de linhas consecutivas da grade (N/P linhas; quando a divisão não é exata, os primeiros processos ficam com uma a mais), mais uma linha fantasma em cima e outra embaixo. O primeiro processo guarda a borda superior (Dirichlet) e o último, a inferior.

**As três fases**, repetidas a cada iteração por todos os processos:

1. **Cálculo:** condições de contorno das bordas esquerda e direita e varredura de Jacobi no próprio bloco, com as mesmas contas da versão sequencial.
2. **Verificação:** cada processo soma `|T_novo − T_antigo|` no seu bloco, e um único `MPI_Allreduce` (soma) entrega o total a todos. Como todos recebem o mesmo valor, todos decidem parar na mesma iteração.
3. **Troca:** cada processo manda a primeira linha do bloco ao vizinho de cima e a última ao de baixo. As duas recepções e os dois envios (`MPI_Irecv` e `MPI_Isend`) começam juntos, e um `MPI_Waitall` espera todos, então as mensagens das duas direções viajam ao mesmo tempo. Elas viram as linhas fantasma do vizinho na próxima iteração. Nas pontas, o vizinho é `MPI_PROC_NULL`, e a borda Dirichlet fica como está. Na última iteração a troca não é feita.

No fim, o campo é juntado no processo 0 (`MPI_Gatherv`), que calcula a soma de T na mesma ordem da versão sequencial e grava o VTK se pedido.

**Equivalência:** o Jacobi não depende da ordem em que as células são atualizadas, e cada célula é calculada com os mesmos valores e as mesmas operações da versão sequencial. Por isso o campo final é idêntico bit a bit. Conferido com N = 16, 64, 100 e 255 e com 1, 2, 3, 4 e 7 processos: o mesmo número de iterações, o mesmo resíduo final e a mesma soma de T em todos os dígitos impressos, e o VTK idêntico byte a byte.

**Tempos das fases:** além das linhas da versão sequencial, o processo 0 imprime o tempo de cada fase (mínimo, média e máximo entre os processos) e uma estimativa da espera pelo processo mais lento:

```
Fases (s), entre os processos: mín méd máx
Cálculo     (s) : ...
Verificação (s) : ...
Troca       (s) : ...
Espera verif.   (s) : ...
Espera troca    (s) : ...
```

O processo que chega por último a uma comunicação quase não espera. Então o mínimo entre os processos estima o custo da comunicação em si, e a média menos o mínimo estima quanto cada processo ficou, em média, esperando o mais lento.

## Rodando no Atlântica (Slurm)

Da raiz do repositório:

```bash
sbatch sequencial.sbatch
```

```bash
sbatch sequencial.sbatch 1024 1e-6 1
```

Os argumentos são `N`, `tol` e o número de repetições. O padrão é `1024 1e-6 1`.

O script:
- pede um nó exclusivo, com limite de 8 h;
- compila no próprio nó de cálculo, porque `-march=native` gera código para a CPU onde compila, e põe o binário numa pasta temporária do job;
- roda o solver preso a um núcleo;
- grava tudo em `saidas/heat-seq-<jobid>.out`.

Limites do Atlântica: **no máximo 2 jobs na fila por usuário**, e o tempo máximo do job depende de quantos nós ele pede:

| Nós | Tempo máximo |
|---|---|
| 1 | 16 h |
| 2 | 8 h |
| 4 | 4 h |
| 8 | 2 h |
| 16 | 1 h |

Por causa do limite de 2 jobs na fila, as repetições devem ficar dentro do mesmo job (3º argumento), e não espalhadas em vários jobs.

Cada repetição termina com uma linha `RESULTADO ...` (iterações, soma de T, tempos e fração fora do laço), fácil de filtrar:

```bash
grep RESULTADO saidas/*.out
```

**Por que `N = 1024` e `tol = 1e-6`:** com 64 processos, cada um fica com 16 linhas. Assim o cálculo de cada iteração pesa mais que a comunicação (`MPI_Allreduce` e troca de bordas), e o speed-up fica mais perto do ideal do que com `N = 512`. Com essa tolerância, a temperatura média para a cerca de 0,45 °C da solução exata.

**Referência do T1 no Atlântica** (job 47421, Xeon E5520, saída em [`saidas/heat-seq-47421.out`](saidas/heat-seq-47421.out)):

| Iterações | Soma de T | Tempo do laço | Fração fora do laço |
|---|---|---|---|
| 2 449 575 | 167156330.0959675014 | 16 515 s (4 h 35 min) | 0,000007 |

A versão paralela tem de dar exatamente o mesmo número de iterações. A soma de T pode diferir nos últimos dígitos, porque a redução soma em outra ordem. O T1 foi medido uma vez só, por causa do tempo; os paralelos são repetidos 8 vezes.

Referência medida com `N = 512` e `tol = 1e-6`: 760 604 iterações, soma de T = 41874765.40..., cerca de 5,5 min por repetição no mesmo i7-1355U.

Se o Atlântica exigir uma partição ou um módulo de compilador, ajuste as linhas comentadas `--partition` e `module load` no início do script.

### Versão paralela (MPI)

O `paralelo.sbatch` compila a versão MPI (`heat_mpi.cpp`, com `mpicxx`) e roda P processos várias vezes:

```bash
sbatch -J <nome> --nodes=<nós> --ntasks-per-node=<P/nós> --time=<limite> paralelo.sbatch P [repetições] [primeira] [N] [tol]
```

O padrão é 8 repetições, começando na 1, com `N = 1024` e `tol = 1e-6`.

Os 12 jobs das 8 repetições de cada P (2 jobs de 4 repetições por P), na ordem sugerida. Os tempos são estimativas do `escala.sbatch` (job de 20 000 iterações), e cada job pede o tempo máximo permitido para o número de nós dele. Como só cabem 2 jobs na fila, cada rodada são 2 jobs ao mesmo tempo: os curtos (2 a 6 h) de dia e os longos (11 a 12 h) à noite.

| Rodada | Quando | P | Repetições | Tempo estimado | Comando |
|---|---|---|---|---|---|
| 1 | dia | 32 | 1 a 4 | 1 h 45 | `sbatch -J heat-p32 --nodes=4 --ntasks-per-node=8 --time=04:00:00 paralelo.sbatch 32 4 1` |
|  |  | 64 | 1 a 4 | 1 h 55 | `sbatch -J heat-p64 --nodes=4 --ntasks-per-node=16 --ntasks-per-core=2 --time=04:00:00 paralelo.sbatch 64 4 1` |
| 2 | dia | 32 | 5 a 8 | 1 h 45 | `sbatch -J heat-p32 --nodes=4 --ntasks-per-node=8 --time=04:00:00 paralelo.sbatch 32 4 5` |
|  |  | 64 | 5 a 8 | 1 h 55 | `sbatch -J heat-p64 --nodes=4 --ntasks-per-node=16 --ntasks-per-core=2 --time=04:00:00 paralelo.sbatch 64 4 5` |
| 3 | dia | 16 | 1 a 4 | 6 h 00 | `sbatch -J heat-p16 --nodes=2 --ntasks-per-node=8 --time=08:00:00 paralelo.sbatch 16 4 1` |
|  |  | 16 | 5 a 8 | 6 h 00 | `sbatch -J heat-p16 --nodes=2 --ntasks-per-node=8 --time=08:00:00 paralelo.sbatch 16 4 5` |
| 4 | noite | 2 | 1 a 4 | 11 h 15 | `sbatch -J heat-p2 --nodes=1 --ntasks-per-node=2 --time=16:00:00 paralelo.sbatch 2 4 1` |
|  |  | 4 | 1 a 4 | 11 h 30 | `sbatch -J heat-p4 --nodes=1 --ntasks-per-node=4 --time=16:00:00 paralelo.sbatch 4 4 1` |
| 5 | dia | 2 | 5 a 8 | 11 h 15 | `sbatch -J heat-p2 --nodes=1 --ntasks-per-node=2 --time=16:00:00 paralelo.sbatch 2 4 5` |
|  |  | 4 | 5 a 8 | 11 h 30 | `sbatch -J heat-p4 --nodes=1 --ntasks-per-node=4 --time=16:00:00 paralelo.sbatch 4 4 5` |
| 6 | noite | 8 | 1 a 4 | 12 h 05 | `sbatch -J heat-p8 --nodes=1 --ntasks-per-node=8 --time=16:00:00 paralelo.sbatch 8 4 1` |
|  |  | 8 | 5 a 8 | 12 h 05 | `sbatch -J heat-p8 --nodes=1 --ntasks-per-node=8 --time=16:00:00 paralelo.sbatch 8 4 5` |

São cerca de 89 horas de job, em uns 2 dias se a fila estiver livre: no 1º dia, as rodadas 1 a 3 e a 4 à noite; no 2º, a 5 de dia (de manhã até a noite) e a 6 à noite. Se um job da rodada acabar antes do outro, já dá para submeter o próximo da lista. Dois jobs de 4 nós ao mesmo tempo (rodadas 1 e 2) precisam de 8 nós livres; se não houver, o segundo espera na fila.

Depois do primeiro job, confira se a linha `RESULTADO` tem `equivalente=sim` e `soma_igual=sim` antes de seguir.

O script:
- confere se o job tem P tarefas e avisa se o número de nós não for o do enunciado;
- usa um processo por núcleo físico, e só usa HT quando há mais processos que núcleos (P = 64);
- alterna os processos entre os dois soquetes de cada nó, para usar os dois controladores de memória;
- compila numa pasta `build/<jobid>` dentro do repositório, visível em todos os nós, e apaga essa pasta no fim;
- imprime uma linha `RESULTADO P=... rep=...` por repetição, com `equivalente=sim` quando o número de iterações bate com o do T1, `soma_igual=sim` quando a soma de T bate em todos os dígitos, e os tempos médios das fases (`calc_s`, `verif_s`, `troca_s`) e das esperas (`espera_verif_s`, `espera_troca_s`).

Se um job for cancelado por tempo, as repetições que terminaram ficam na saída. Para completar as que faltaram, use o 3º argumento. Por exemplo, se o job de P = 32 parou depois da 7ª:

```bash
sbatch -J heat-p32 --nodes=4 --ntasks-per-node=8 --time=04:00:00 paralelo.sbatch 32 3 8
```

**Rede:** os nós do Atlântica têm 4 placas de 1 Gb/s (`eno1` a `eno4`), sem InfiniBand, e o Open MPI usa todas por padrão. No primeiro teste com P = 32 (job 47521), a troca de bordas de um processo levou cerca de 1,3 ms por iteração, o tempo de duas mensagens de 8 KB a 100 Mb/s. O `rede.sbatch` mede a troca entre os nós de duas formas, com todas as placas e com cada uma sozinha: um ping-pong (`pingpong.cpp`) entre dois processos em nós diferentes, que dá a latência e a velocidade para mensagens de 8 B a 4 MB (8 KB é o tamanho de uma linha de borda com N = 1024), e 20 000 iterações do solver com P = 32, que dão o tempo por iteração. O ping-pong também roda dentro de um nó, como referência:

```bash
sbatch rede.sbatch
```

Resultado do primeiro teste (P = 32, troca com dois `MPI_Sendrecv` em sequência):

| Placa | Ping-pong 8 KB (ida) | Ping-pong 4 MB | Solver, por iteração |
|---|---|---|---|
| mesmo nó (memória) | 6 µs | 24,8 Gb/s | — |
| todas (padrão do Open MPI) | 199 µs | 3,2 Gb/s | 1488 µs |
| eno1 | 197 µs | 934 Mb/s | 673 µs |
| eno2 | não terminou | — | 1881 µs |
| eno3 | não terminou | — | 680 µs |
| eno4 | 142 µs | 936 Mb/s | 1876 µs |

Cada placa chega a 1 Gb/s, mas uma linha de 8 KB leva de 140 a 200 µs entre nós (66 µs de transmissão e o resto de latência do TCP), 30 vezes mais que dentro de um nó. Com todas as placas, o Open MPI divide cada mensagem entre elas, e as placas lentas em algum par de nós atrasam todo mundo. Por isso o `paralelo.sbatch` usa `BTL_IF=eno1` por padrão; `BTL_IF= sbatch ...` (vazio) volta a usar todas.

Depois desse teste, a troca passou a usar `MPI_Isend`/`MPI_Irecv` nas duas direções ao mesmo tempo, com um só `MPI_Waitall`, para as mensagens para cima e para baixo viajarem juntas.

### Prévia da escalabilidade

Antes dos jobs longos, o `escala.sbatch` roda, num único job de 4 nós, 20 000 iterações com P = 2, 4, 8, 16, 32 e 64, cada um com os nós do enunciado e com `--por-processo`. No fim, mostra para cada P o tempo por iteração e a estimativa de uma repetição completa, do speed-up e da eficiência em relação ao T1:

```bash
sbatch escala.sbatch
```

```
ESCALA P=32 us_por_iteracao=... repeticao_min=... speedup=... eficiencia=...
```

Com essas estimativas, dá para conferir se a divisão das repetições em jobs cabe nos limites do cluster.

### Resultados

`N = 1024`, `tol = 1e-6`, com a troca por `MPI_Isend`/`MPI_Irecv` e a placa `eno1`. Todas as repetições deram as mesmas 2 449 575 iterações do T1 e a mesma soma de T, dígito por dígito. Speed-up = T1 / Tp, com T1 = 16 515,47 s; eficiência = speed-up / P. Fases: média entre os processos e entre as repetições.

| P | Nós | Repetições | Laço (s), média ± desvio | Speed-up | Eficiência | Cálculo (s) | Verificação (s) | Troca (s) | Saídas |
|---|---|---|---|---|---|---|---|---|---|
| 1 | atlantica01 | 1 | 16 515,5 | 1,00 | 1,00 | — | — | — | [47421](saidas/heat-seq-47421.out) |
| 2 | atlantica01 | 8 | 8417,3 ± 15,3 | 1,96 | 0,98 | 8267 | 63 | 86 | [47744](saidas/heat-p2-47744.out), [47896](saidas/heat-p2-47896.out) |
| 4 | atlantica01 | 8 | 7185,8 ± 8,7 | 2,30 | 0,57 | 7013 | 74 | 98 | [48711](saidas/heat-p4-48711.out), [48710](saidas/heat-p4-48710.out) |
| 8 | atlantica01 | 4 | 6549,4 ± 2,6 | 2,52 | 0,31 | 6355 | 78 | 117 | [48227](saidas/heat-p8-48227.out) |
| 16 | 2 | 8 | 5433,6 ± 34,6 | 3,04 | 0,19 | 4793 | 447 | 193 | [47718](saidas/heat-p16-47718.out), [47719](saidas/heat-p16-47719.out) |
| 32 | 4 | 8 | 1534,4 ± 56,9 | 10,76 | 0,34 | 682 | 646 | 206 | [47708](saidas/heat-p32-47708.out), [47716](saidas/heat-p32-47716.out) |
| 64 | 4 (HT) | 8 | 1849,9 ± 112,6 | 8,93 | 0,14 | 718 | 881 | 250 | [47709](saidas/heat-p64-47709.out), [47717](saidas/heat-p64-47717.out) |

- **Até 8 processos (1 nó)**, quase todo o tempo é cálculo, e o ganho diminui a cada P: o solver é limitado pela banda de memória do nó, que os processos dividem. Com P = 2, um processo em cada soquete usa os dois controladores de memória, e o speed-up chega a 1,96.
- **Com 16 e 32 processos**, cada nó novo traz mais banda de memória. Com P = 32, cada processo fica com 32 linhas, os dados dos 4 processos de cada soquete (uns 7 MB) cabem na cache L3, e o speed-up dá um salto. A comunicação (verificação e troca) passa a pesar tanto quanto o cálculo.
- **Com 64 processos**, os dois processos de cada núcleo (HT) dividem as mesmas unidades e a mesma cache, e a soma global passa por mais processos: o tempo piora em relação a P = 32.

Os jobs de 1 nó foram medidos no atlantica01, o mesmo nó do T1 (ver a próxima seção). As repetições 5 a 8 do P = 8 caíram no atlantica04 e ficaram fora da média ([48228](saidas/heat-p8-48228.out)), assim como as primeiras do P = 4, no atlantica03 e no atlantica07 ([47745](saidas/heat-p4-47745.out), [47897](saidas/heat-p4-47897.out)).

### Memória dos nós

Num código limitado pela memória, como este, o nó em que o job cai faz diferença. Os nós do Atlântica têm a mesma memória declarada (16 GB, 2 pentes de 4 GB em cada soquete), mas não a mesma banda. O `memoria.sbatch` mede isso em poucos minutos, nos nós escolhidos:

```bash
sbatch -w atlantica01,atlantica04 memoria.sbatch
```

Para cada nó, mostra a memória de cada soquete e os pentes de cada controlador, mede a banda com o `memoria.cpp` (cópia e triad, no estilo do STREAM) com 1, 2, 4 e 8 processos, e roda o solver por 5000 iterações com P = 2 e P = 8:

| | atlantica01 | atlantica04 |
|---|---|---|
| Banda, 1 processo (triad) | 7,7 GB/s | 5,3 GB/s |
| Banda máxima do nó (triad) | 17,6 GB/s | 10,6 GB/s |
| Solver, P = 8 (por iteração) | 2677 µs | 4389 µs |

A razão entre as bandas máximas (1,66) é praticamente a razão entre os tempos do solver (1,64). No atlantica04, um processo por soquete já esgota a banda, e o tempo não cai de P = 2 para P = 8. A diferença deve vir da configuração da BIOS (no atlantica04, o Linux nem controla a frequência do processador), que só o administrador consegue ver.

Na prática, isso serve para dois cuidados:
- **comparar no mesmo nó:** para medir speed-up com jobs de 1 nó, fixe o nó do T1 com `-w` (por exemplo, `sbatch -w atlantica01 ...`);
- **escolher nós:** antes de uma bateria longa, o `memoria.sbatch` mostra em minutos quais nós têm mais banda.

Variáveis opcionais: `MPI_SRC` (fontes, padrão `heat_mpi.cpp vtkWriter.cpp`), `MPICXX`, `LAUNCHER` e `BTL_IF`. Se o MPI do Atlântica não funcionar com `srun`, use `LAUNCHER=mpirun`:

```bash
LAUNCHER=mpirun sbatch -J heat-p2 --nodes=1 --ntasks-per-node=2 --time=16:00:00 paralelo.sbatch 2 5 1
```

## Otimizações

Comparadas com o código original:

1. **Sem saída dentro do laço.** O original imprimia uma linha por iteração e o campo inteiro no final. Agora só o resumo é impresso, e o VTK e o campo só com `--vtk` e `--print`.
2. **Troca de ponteiros em vez de cópia.** O original copiava a grade inteira (`oldTemperature = temperature`) a cada iteração.
3. **Arrays planos e contíguos** (`std::vector<double>` de (N+2)² posições) no lugar de `vector<vector<double>>`.
4. **Resíduo calculado no mesmo laço da atualização**, sem o array `residualField` e sem um segundo laço sobre a grade.
5. **Coeficientes já divididos por `a_P`.** São quatro arrays em vez de cinco, e não há divisão por célula a cada iteração.
6. **Bordas mais baratas.** As linhas Dirichlet, que são constantes, são escritas uma vez só. A borda Robin usa dois coeficientes pré-calculados por linha, em vez de um `std::map::at` por célula a cada iteração.
7. **N, tolerância e trava lidos da linha de comando**, e Makefile com `-O3 -march=native`.

**Correção:** no original, as condições de contorno eram aplicadas *depois* de copiar o campo para `oldTemperature`, mas a varredura lê `oldTemperature`. Por isso as células fantasma ficavam uma iteração atrasadas. O resultado final é o mesmo, mas o original levava mais iterações (1666 contra 1618 para N = 16). Com a ordem corrigida no código original, as duas versões dão o mesmo número de iterações e o mesmo campo (conferido para N = 16 e N = 64).

### Tempo (mesma máquina, 10 000 iterações fixas, `-O3 -march=native`)

| N | Original | Otimizado | Ganho |
|---|---|---|---|
| 128 | 0,23 s | 0,11 s | 2,1× |
| 256 | 1,37 s | 0,70 s | 2,0× |
| 512 | 8,18 s | 3,95 s | 2,1× |
| 1024 | 40,2 s | 19,4 s | 2,1× |

Para N grande, o laço é limitado pela memória: por célula, ele lê quatro coeficientes e escreve um valor novo.

## Visualização

| Mapa de materiais | Temperatura |
|---|---|
| ![](results/Case_1_MaterialMap.png) | ![](results/Case_1_Temperature.png) |
| ![](results/Case_2_MaterialMap.png) | ![](results/Case_2_Temperature.png) |
| ![](results/Case_3_MaterialMap1.png) | ![](results/Case_3_Temperature.png) |
