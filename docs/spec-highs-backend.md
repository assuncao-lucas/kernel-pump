# Spec: backend HiGHS (`solver=highs`) para a Kernel Pump

**Status:** M0–M3 implementados e testados no Windows/MSVC e no Linux/GCC, regressão com `solver=cpx` sem diferenças (ver "Estado da implementação"); M4 fora desta release
**Branch:** `feature/highs-interface`, criado a partir de `feature/mipster-interface`
**Escopo:** `include/kernelpump/`, `src/`, `tests/`, `cmake/`, `vcpkg.json`, docs
**Documento de origem:** https://claude.ai/artifact/8KjA2aHww9fpTMZuYHPc4m (este arquivo é a versão de trabalho)

## Objetivo e escopo

Adicionar o HiGHS como quarto backend de produção, selecionado com `solver=highs`, através de uma classe `HiGHSModel` (o HiGHS já tem uma classe `HighsModel`, daí a grafia) que implementa `MIPModelI` (`include/kernelpump/mipmodel.h`). FP, KP, `submip` e `method=solver` passam a rodar sobre o HiGHS sem nenhuma mudança em `feaspump.cpp`, `kernelpump.cpp` ou nos heurísticos.

**Entra (v1):**

- `src/highsmodel.cpp` + `include/kernelpump/highsmodel.h`, usando a API C++ do HiGHS (`Highs.h`).
- `cmake/modules/FindHIGHS.cmake` (ou `find_package(highs CONFIG)`), feature macro `HAS_HIGHS`, dependência opcional no `vcpkg.json`.
- Seleção em `src/main.cpp` (`solver=highs`), chaves `highs.*` opcionais.
- Teste `tests/highsmodel_test.cpp`, com comparação campo a campo contra `CPXModel` quando o CPLEX estiver compilado.
- README, CHANGELOG, CLAUDE.md e a skill `kernel-pump-internals` atualizados.

**Fica fora (v1):**

- MIP presolve com crush/uncrush: `presolve()` não reporta reduções e FP/KP rodam sobre o modelo original, como em Gurobi e MIPster. O presolve do HiGHS é o marco v2 (seção de entrega).
- Mudar o solver padrão de `method=solver` (continua MIPster quando compilado, senão CPLEX).
- Novas configs em `settings/all` e qualquer experimento comparativo publicável: isso é um passo posterior, com protocolo próprio.
- PDLP do HiGHS (`solver=pdlp` interno ao HiGHS) como método de LP: só se o FP com `lpopt('A')` precisar.

## Contexto: o que a interface exige

O `HiGHSModel` deve seguir o molde do `MipsterModel` (`src/mipstermodel.cpp`), que já resolveu os mesmos problemas para um solver open-source sem presolve: tipos de coluna espelhados, linhas em forma lower/upper, offset do objetivo rastreado na classe e FeasOpt reescrito como LP. As convenções de referência são sempre as do `CPXModel`, porque FP e KP foram escritos contra elas.

| Backend | API | Presolve MIP | FeasOpt | Situação |
| --- | --- | --- | --- | --- |
| CPLEX (`cpx`) | C | sim (crush/uncrush) | `CPXfeasopt` | referência, todos os experimentos publicados |
| Gurobi (`grb`) | C | não | `GRBfeasrelax` | funciona, exige `grb.licenseFile` |
| MIPster (`mipster`) | C (CBC) | não | LP min-soma | padrão de `method=solver` quando compilado |
| **HiGHS (`highs`)** | **C++** | **não (v1), sim (v2)** | **LP min-soma** | **este spec** |

Os pontos da interface que FP/KP realmente exercitam, e que portanto definem "funciona":

- **LP repetido com warm start**: `lpopt(method, decrease_tol, initial)` com `'S'`, `'P'`, `'D'`, `'B'`, `'A'` (barreira sem crossover); o FP resolve centenas de LPs por run sobre o mesmo objeto, mudando só custos e limites.
- **`switchToLP()` / `switchToMIP()`**: o primeiro relaxa a integralidade; o segundo é *no-op* em CPLEX e MIPster, e `feaspump.cpp` depende disso.
- **`updateModelVarBounds()`**: o KP abre/fecha buckets mudando o limite superior de binárias entre 0 e 1. Uma binária com `ub=0` continua sendo `'B'` para `ctypes()`.
- **`findSetOfConflictingVariables()`**: o reparo de kernel do KP (FeasOpt MIN_SUM com penalidade unitária nos `ub` das binárias inativas).
- **`reduced_costs()`** após LP, com o sinal da convenção CPLEX (o KP ordena variáveis por eles).
- **`mipopt()`** com limites de tempo, nós e soluções, para `method=solver` e `submip`; `isInfeasibleOrTimeReached()` e `isProvenInfeasible()` distinguindo "provado inviável" de "limite atingido".
- **`clone()`** barato e independente: KP e `submip` clonam o modelo e esperam que o clone herde parâmetros e base.
- **Codificação de linhas**: `sense()`/`rhs()`/`range()` seguem o CPLEX (`R` com `rhs` = extremo inferior), enquanto `row()` devolve `rhs` = extremo superior e `rngval ≥ 0` (ver `normalizeRangedRow`).

## Build e dependências

O HiGHS entra como dependência opcional, detectada como as demais: encontrado → `HAS_HIGHS=1` e `src/highsmodel.cpp` compilado; ausente → `solver=highs` lança "Did not compile support for solver highs". Versão: **HiGHS 1.16.0**, a do *baseline* atual do vcpkg. A 1.16.1 (2 dez 2026; [releases](https://github.com/ERGO-Code/HiGHS/releases)) ainda não está nesse baseline, e atualizá-lo mudaria também boost e zlib. Mínimo aceito: 1.14.

**Por que a API C++ e não a C.** Diferente do MIPster (binário MinGW, só a API C é segura), o HiGHS é compilado pelo mesmo toolchain do projeto (vcpkg no Windows, GCC no Linux), então não há problema de ABI. A API C++ expõe `presolve()`/`getPresolvedLp()`/`postsolve()`, `getLp()` e callbacks com menos código de cola. Se um dia for preciso linkar um binário pré-compilado de outro compilador, trocar para `highs_c_api.h` fica confinado a `highsmodel.cpp`.

**Licença.** O HiGHS é MIT, mas um build com o solver de pontos interiores HiPO passa a ser Apache 2.0 ([newsletter HiGHS 26.0](https://highs.dev/assets/HiGHS_Newsletter_26_0.pdf)). Decidido: build sem HiPO, licença MIT; registrar isso no README.

**Como encontrar o HiGHS:**

1. Windows: adicionar `highs` ao `vcpkg.json` como *feature* opcional (`"features": {"highs": {"dependencies": ["highs"]}}`), ativada com `-DVCPKG_MANIFEST_FEATURES=highs`, para não forçar a compilação do HiGHS em quem não o usa. Triplet `x64-windows-static-md`, como o resto. Confirmar no M0 que a porta vcpkg está em 1.16.x; se estiver atrás, usar `HIGHS_HOME` apontando para um build próprio.
2. Linux: `find_package(highs CONFIG)` sobre um install do HiGHS (o pacote CMake do HiGHS exporta o alvo `highs::highs`), com `HIGHS_HOME` como dica (`-DHIGHS_HOME=/opt/highs`), seguindo o padrão de `MIPSTER_HOME`/`GUROBI_HOME`.
3. `cmake/modules/FindHIGHS.cmake` só como fallback, para installs sem config CMake (procura `Highs.h` em `include/highs` e `libhighs`), criando o alvo importado `Highs::Highs`.

No `CMakeLists.txt`, `find_package(HIGHS)` usa `cmake/modules/FindHIGHS.cmake`, que tenta primeiro o pacote CMake do próprio HiGHS (`highs::highs`) e só depois procura `Highs.h`/`libhighs`; nos dois casos expõe o alvo `Highs::Highs`. Um bloco gêmeo do de `MIPSTER_FOUND`:

```cmake
find_package(HIGHS)   # cmake/modules/FindHIGHS.cmake
# ...
if (HIGHS_FOUND)
  target_compile_definitions(libkp PUBLIC HAS_HIGHS=1)
  target_compile_definitions(kp PUBLIC HAS_HIGHS=1)
  target_sources(libkp PRIVATE src/highsmodel.cpp)
  target_link_libraries(libkp PUBLIC Highs::Highs)
  add_executable(highsmodel_test tests/highsmodel_test.cpp)
  target_link_libraries(highsmodel_test PRIVATE Kp::Lib)
endif()
```

No Windows o vcpkg entrega a lib estática (`highs.lib`, triplet `x64-windows-static-md`), então não há DLL para copiar.

O subprojeto `results/` não precisa de mudança: ele só lê arquivos `.sol`.

## Mapeamento de MIPModelI para a API do HiGHS

`HiGHSModel` detém um objeto `Highs` (por `std::unique_ptr`) e um pequeno estado espelhado: tipos de coluna (`'C'`, `'I'`, `'B'`), qual foi o último solve (`None`, `LP`, `MIP`) e os parâmetros da interface. Os nomes de métodos abaixo são os da API C++ do HiGHS, conferidos no `Highs.h` da 1.16.0.

**Conflito de nomes.** O `Highs.h` declara um `enum class ObjSense` global, igual ao de `mipmodel.h`. Como o HiGHS é C++, não dá para incluí-lo dentro de um namespace (os nomes mangled mudariam). `highsmodel.cpp` renomeia o enum do HiGHS com um `#define ObjSense HighsObjSense` em volta do include, e as duas únicas funções não-inline que recebem esse enum (`changeObjectiveSense`/`getObjectiveSense`) são chamadas pela API C (`Highs_changeObjectiveSense`/`Highs_getObjectiveSense`), que não tem nomes mangled.

**Resultado do último solve.** O HiGHS invalida a solução a cada mudança no modelo, mas FP e KP leem a última solução depois de mudar custos e limites. `HiGHSModel` copia o resultado de cada `run()` (status, ponto, custos reduzidos, contadores) e todas as consultas leem essa cópia; só mudanças estruturais (linhas/colunas) a descartam.

### Dados do modelo

| MIPModelI | HiGHS | Observação |
| --- | --- | --- |
| `readModel` | `readModel(file)` | MPS/LP, gz incluído. Depois, preencher `types`: coluna `kInteger` com limites [0,1] vira `'B'`. |
| `writeModel` | `writeModel(file)` | Formato pela extensão; `format` diferente de `""`/mps/lp lança erro. |
| `nrows`, `ncols`, `nnz` | `getNumRows`, `getNumCols`, `getNumEntries` | |
| `lbs`, `ubs`, `objcoefs` | `getLp().col_lower_`, `col_upper_`, `col_cost_` | Traduzir ±`kHighsInf` ↔ ±`INFBOUND` (1e20) na fronteira da classe. |
| `objOffset` (get/set) | `getLp().offset_` / `changeObjectiveOffset` | O HiGHS guarda o offset do MPS: não é preciso o `probeObjOffset()` do MIPster. |
| `objSense` (get/set) | `getObjectiveSense` / `changeObjectiveSense` | `ObjSense::MIN` ↔ `kMinimize`. |
| `ctypes` (get) | espelho `types` | O HiGHS só conhece `kContinuous`/`kInteger`: o `'B'` vive no espelho e não muda quando o KP põe `ub=0`. |
| `ctype`, `ctypes` (set) | `changeColIntegrality` / `changeColsIntegrality` | `'B'` e `'I'` → `kInteger`; `'B'` também faz `ub = min(ub,1)`, `lb = max(lb,0)`. |
| `sense`, `rhs`, `range` | `getLp().row_lower_`, `row_upper_` | Converter com o `rowFromBounds()` já existente em `mipstermodel.cpp`, promovido para um header comum (`include/kernelpump/rowbounds.h`) em vez de copiado. |
| `row`, `rows`, `col`, `cols` | `getRows`/`getCols` (ou `getLp().a_matrix_`) | `rows()` precisa de CSR: pedir por linha ou transpor uma vez. `row()` devolve `rhs` = extremo superior. |
| `colNames`, `rowNames` | `getLp().col_names_`, `row_names_` | Vetor vazio quando o arquivo não tem nomes: gerar `C<j>`/`R<i>`. |
| `addEmptyCol`, `addCol` | `addCol` + `changeColIntegrality` + `passColName` | |
| `addRow` | `addRow(lower, upper, cnt, idx, val)` + `passRowName` | Sentido → limites com `boundsFromRow()` (`rowbounds.h`): `L` (−inf, rhs), `G` (rhs, +inf), `E` (rhs, rhs), `R` com a semântica do `CPXaddrows`: [rhs, rhs+rngval] se rngval ≥ 0, senão [rhs+rngval, rhs]. |
| `delRow(s)`, `delCol(s)` | `deleteRows(from, to)`, `deleteCols(from, to)` | Apagar também a faixa de `types`. |
| `lb`, `ub`, `lbs`, `ubs`, `fixCol` | `changeColBounds` / `changeColsBounds(set)` | As versões em lote viram uma única chamada. |
| `objcoef(s)` | `changeColCost` / `changeColsCost(set)` | O FP muda o objetivo inteiro a cada iteração: usar sempre o lote. |
| `updateModelVarBounds` | `changeColsBounds(set)` | Coletar os índices dos bitsets e mandar duas chamadas (entrando: ub=1; saindo: ub=0), não uma por variável. |

### Resolução e solução

| MIPModelI | HiGHS | Observação |
| --- | --- | --- |
| `lpopt('S')` | `solver=choose` | |
| `lpopt('D')` / `lpopt('P')` | `solver=simplex`, `simplex_strategy=1` / `4` | Dual serial e primal. |
| `lpopt('B')` / `lpopt('A')` | `solver=ipm`, `run_crossover=on` / `off` | `'A'` é a contrapartida de `CPX_NONBASIC_SOLN`. |
| `lpopt` (comum) | `run()` | Nunca lança em LP inviável; retorna `false` só se `run()` devolver `HighsStatus::kError`. Com `solve_relaxation=true`, resolve a relaxação mesmo que ainda haja integralidade no modelo. |
| warm start | automático | O `Highs` mantém a base entre `run()` quando só custos e limites mudam, que é o padrão do FP. `decrease_tol` e `initial` são ignorados, como no CPLEX. |
| `mipopt` | `run()` com `solve_relaxation=false` | Ao contrário do CBC, o HiGHS aceita modificações depois de um solve MIP: não é preciso resolver um clone. Com `timeLimit ≤ 0`, não chama `run()` e reporta `kTimeLimit` sem solução. |
| `switchToLP` | `changeColsIntegrality` → `kContinuous` | O espelho `types` também vira `'C'`, como faz a troca de tipo de problema no CPLEX (e o `MipsterModel`). |
| `switchToMIP` | no-op | Igual ao `CPXModel`; o `feaspump.cpp` depende disso. |
| `objval` | c'x + offset, com o ponto guardado e o objetivo atual | Segue mudanças de objetivo e de offset feitas depois do solve, como no `MipsterModel` (o FP zera o offset depois do solve). |
| `sol` | cópia de `getSolution().col_value` | Lança se o último solve não deixou ponto. |
| `reduced_costs` | cópia de `getSolution().col_dual` | Só após LP. Mesmo sinal do CPLEX também em maximização, sem ajuste (confirmado pela comparação com `CPXModel`). |
| `isPrimalFeas` | `getInfo().primal_solution_status == kSolutionStatusFeasible` | MIP: existe solução incumbente. |
| `status` | `int(getModelStatus())` | Código cru, usado só em log. |
| `isInfeasibleOrTimeReached` | `kInfeasible`, `kUnboundedOrInfeasible`, `kTimeLimit`, ou MIP sem solução | Mesma semântica do `CPXModel`: limite de iterações e interrupção não contam (a interrupção é vista por `aborted()`). |
| `isProvenInfeasible` | `kInfeasible` ou `kUnboundedOrInfeasible` | Como no `CPXModel`, que conta `CPX_STAT_INForUNBD`. |
| `terminationReason` | `modelStatusToString(status)` | |
| `intAttr` | `getInfo()`: `mip_node_count`, `simplex_iteration_count`, `ipm_iteration_count`, `pdlp_iteration_count` | `NodesLeft` não existe no `HighsInfo`: devolver 0 e documentar. |
| `dblAttr(MIPDualBound)` | `getInfo().mip_dual_bound` | |
| `writeSol` | `writeSolution(file, style)` | |
| `clone` | novo `Highs` + `passModel(getLp())` + `passOptions(getOptions())` + `setBasis(getBasis())` | O clone herda parâmetros e base (o KP clona e espera warm start) e copia o espelho `types`. |

### Kernel repair e presolve

- **`findSetOfConflictingVariables`**: reutilizar a reformulação do MIPster (LP que minimiza a soma das binárias inativas com seus `ub` removidos), que só usa métodos da interface. Decidido: mover esse código de `MipsterModel` para uma função livre `feasOptMinSumByLP(MIPModelI&, ...)` usada pelos dois backends. A `Highs::feasibilityRelaxation()` nativa não é usada. `optimize_set=false` (refinamento de conflito) lança erro, como no MIPster.
- **`presolve`/`presolvedModel`/`postsolve*` (v1)**: `presolve()` avisa uma vez e retorna `true`, `presolvedmodel_impl()` retorna `nullptr` e as funções de solução são identidade, exatamente como em `MipsterModel`. O FP e o KP já tratam `nullptr` como "sem reduções".
- **Presolve (v2)**: `Highs::presolve()` + `getPresolvedLp()` geram o `HiGHSModel` reduzido; `postsolveSolution(preX)` chama `postsolve()` com uma `HighsSolution` só primal e devolve `getSolution().col_value`. O HiGHS não tem *crush* público, então `presolveSolution()` não tem implementação: quando o FP recebe um ponto inicial (`xStartFrac`, `feaspump.cpp:679`), o backend tem de recusar o presolve. A forma limpa é um método `virtual bool canCrush() const` em `MIPModelI` que o FP consulta antes de presolver.

## Parâmetros, seed, tempo e logging

Os parâmetros ficam numa struct `HiGHSParams` dentro do objeto e são aplicados com `setOptionValue` antes de cada `run()`, como faz o `MipsterModel`. Assim, valores definidos antes de `readModel()` (o que `main.cpp` faz) e clones os preservam. Nomes e padrões das opções conferidos na [página de opções do HiGHS](https://ergo-code.github.io/HiGHS/dev/options/definitions/).

| MIPModelI | Opção HiGHS | Padrão HiGHS | Observação |
| --- | --- | --- | --- |
| `Threads` | `threads` | 0 (automático) | O pool de threads do HiGHS é global e criado no primeiro `run()`: o valor tem de estar definido antes dele. `main.cpp` já fixa 1 thread antes de resolver quando `multiThreading=0`. |
| `SolutionLimit` | `mip_max_improving_sols` | ilimitado | |
| `NodeLimit` | `mip_max_nodes` | ilimitado | Usado pelo `submip`. |
| `IterLimit` | `simplex_iteration_limit` (e `ipm_iteration_limit`) | ilimitado | |
| `Presolve` | `presolve` (`on`/`off`) | `choose` | Presolve interno do solve, sem relação com o presolve MIP de FP/KP. |
| `Emphasis` = 1 | `mip_heuristic_effort` | 0.05 | Sem equivalente direto à ênfase de viabilidade do CPLEX. Decidido: 1 → `mip_heuristic_effort=0.3`. |
| `FeasOptMode` | — | — | Só MIN_SUM (0); outros modos avisam uma vez e usam MIN_SUM. |
| `PdlpWarmStart` | — | — | Guardado, sem efeito. |
| `TimeLimit` | `time_limit` | infinito | Ver abaixo. |
| `FeasibilityTolerance` | `primal_feasibility_tolerance` | 1e-7 | CPLEX usa 1e-6. |
| `IntegralityTolerance` | `mip_feasibility_tolerance` | 1e-6 | CPLEX usa 1e-5. `main.cpp` copia esse valor para `fp.integralityEps`. |
| `WorkMem` | — | — | Guardado, sem efeito. |
| `seed()` | `random_seed` | 0 | `main.cpp` passa `seed % 2^31`, dentro da faixa aceita. |
| `logging()` | `output_flag`, `log_to_console` | `true` | Padrão do backend: `false`; em `SILENT_EXEC` nunca liga. |

**Tolerâncias.** Os padrões do HiGHS são 10× mais apertados que os do CPLEX. Decidido: manter os padrões do HiGHS, porque `fp.integralityEps` vem do backend e a dupla checagem de viabilidade em `main.cpp` usa tolerância própria. Alinhar com o CPLEX (1e-6 / 1e-5) mudaria a trajetória do FP.

**Limite de tempo.** O `time_limit` do HiGHS é acumulado ao longo da vida do objeto `Highs`: `Highs::run()` chama `timer_.start()`, que não zera o relógio, e o simplex compara `timer_.read()` com `time_limit` (código da 1.16.0). O FP chama `run()` centenas de vezes no mesmo objeto, então `applyParams()` passa `time_limit = getRunTime() + limite pedido`. Na interface, `TimeLimit` continua sendo um valor por solve, como no CPLEX. O `highsmodel_test` cobre isso: o teste falha sem a correção e passa com ela.

**Ctrl-C.** `handleCtrlC(true)` instala um handler de `SIGINT` que liga uma flag global, como no MIPster. O `HiGHSModel` registra um callback com `setCallback` e ativa `kCallbackSimplexInterrupt`, `kCallbackIpmInterrupt` e `kCallbackMipInterrupt` via `startCallback`. Quando a flag está ligada, o callback põe `user_interrupt = 1` e o solve termina com `kInterrupt`. `aborted()` lê a flag ([callbacks do HiGHS](https://ergo-code.github.io/HiGHS/dev/callbacks/)).

**Reprodutibilidade.** Com `threads=1` e `random_seed` fixo, o HiGHS deve ser determinístico. O M1 confere isso rodando o mesmo LP e o mesmo MIP duas vezes. O KP continua não sendo reprodutível bit a bit, porque o orçamento por bucket vem do relógio.

## Integração em main.cpp, configs e documentação

Nenhum arquivo de algoritmo muda. A integração se resume a um bloco em `src/main.cpp`, ao lado dos de Gurobi e MIPster:

```cpp
#ifdef HAS_HIGHS
#include "kernelpump/highsmodel.h"
#endif
// ...
#ifdef HAS_HIGHS
	if (solver == "highs")
	{
		model = MIPModelPtr(new HiGHSModel());
		consoleInfo("HiGHS {}", HiGHSModel::version());
	}
#else
	if (solver == "highs")
		throw std::runtime_error(fmt::format("Did not compile support for solver {}", solver));
#endif
```

- **Solver padrão**: não muda. `method=solver` sem `solver=` continua indo para MIPster quando compilado, senão CPLEX.
- **Chaves de config**: nenhuma é obrigatória. `highs.*` fica reservado para ajustes específicos que surgirem nos testes (por exemplo `highs.mipHeuristicEffort`), lidas em `main.cpp` e repassadas por setters de `HiGHSModel`, sem mexer em `MIPModelI`.
- **Configs em `settings/all`**: nenhuma nova nesta entrega. Para rodar qualquer config existente sobre o HiGHS, basta o override `solver=highs` na linha de comando. Configs numeradas novas só entram junto com um desenho experimental.
- **Versão no `.sol`**: registrar a versão do HiGHS no log, como já é feito para o MIPster, para que um resultado seja rastreável.

Documentação a atualizar na mesma entrega:

| Arquivo | Mudança |
| --- | --- |
| `README.md` | Seção "HiGHS (experimental)": como instalar (vcpkg feature / `HIGHS_HOME`), `solver=highs`, ausência de presolve MIP no v1, licença MIT (build sem HiPO). |
| `CLAUDE.md` | Linha na tabela de requisitos e menção ao `highsmodel_test` na lista de executáveis de teste. |
| `CHANGELOG.md` | Entrada "HiGHS solver backend" na próxima release. |
| `.claude/skills/kernel-pump-internals` | Particularidades do backend: espelho de tipos, codificação de linhas, comportamento de `time_limit`. |
| `CMakePresets.json` | Opcional: preset `windows-release-highs` com `VCPKG_MANIFEST_FEATURES=highs`. |

## Testes

O backend está pronto quando os três níveis abaixo passam. Os dois primeiros rodam na máquina Windows (CPLEX Community, limite de 1000 variáveis/linhas); o terceiro precisa da máquina Linux com CPLEX completo.

**1. `highsmodel_test <scratch dir>`** (`tests/highsmodel_test.cpp`), no molde de `mipstermodel_test`:

- Parte 1, valores calculados à mão em modelos minúsculos: leitura de MPS com offset no objetivo, linhas `L`/`G`/`E`/`R` (incluindo `R` com `RANGES` negativo), binária que continua `'B'` após `ub=0`, `addRow`/`delRows`, `switchToLP`, LP ótimo, LP inviável (`isProvenInfeasible`), MIP com limite de nós, `clone()` independente do original.
- Comportamento do `time_limit`: duas chamadas seguidas de `run()` no mesmo objeto, cada uma com limite curto, devem respeitar o limite por chamada.
- Determinismo: mesmo LP e mesmo MIP resolvidos duas vezes com `threads=1` e a mesma seed dão resultados idênticos.
- `findSetOfConflictingVariables` num kernel inviável conhecido.
- Parte 2, só com `HAS_CPLEX`: os mesmos arquivos lidos por `CPXModel` e `HiGHSModel`, comparados campo a campo (`sense`, `rhs`, `range`, `row()`, `objOffset`, `ctypes`, objetivo do LP, sinais dos custos reduzidos em min e max).

**2. Fumaça ponta a ponta**, com `kp` em instâncias pequenas do MIPLIB que cabem no CPLEX Community: `method=solver`, `method=feaspump` e `method=kernelpump` (com `kp.heuristic=feaspump` e `kp.heuristic=submip`) sobre `solver=highs`. Critério: o `.sol` é escrito e a dupla checagem de viabilidade de `main.cpp` passa.

**3. Regressão.** A entrega não pode mudar nenhum resultado com `solver=cpx`. A refatoração de `rowFromBounds` e de `feasOptMinSumByLP` toca o `MipsterModel`, então também rodar `mipstermodel_test`. A suíte `kernel-pump-regression` roda na máquina Linux, lembrando que o golden set está desatualizado desde o seeding do solver e precisa ser regravado antes.

## Plano de entrega

Marcos em sequência, cada um num commit próprio, no branch `feature/highs-interface`. O backend fica utilizável ao fim do M3; o M4 fica fora desta release.

1. **M0, dependência.** HiGHS 1.16.1 via vcpkg feature no Windows e `HIGHS_HOME` no Linux; bloco CMake e `HAS_HIGHS`; um esqueleto de `HiGHSModel` que só lê o modelo e imprime `version()`. Conferir no `Highs.h` instalado cada assinatura usada na seção de mapeamento, e se `solve_relaxation` existe. *Pronto quando:* `kp.exe` compila com e sem HiGHS, no MSVC e no GCC.
2. **M1, dados e LP.** Leitura e escrita, acesso aos dados, modificações, `lpopt`, solução, custos reduzidos, parâmetros, seed, Ctrl-C, `clone`. Refatorar `rowFromBounds` para o header comum. *Pronto quando:* a Parte 1 de `highsmodel_test` passa, incluindo `time_limit` e determinismo.
3. **M2, MIP e kernel repair.** `mipopt`, status, `isProvenInfeasible`, atributos; mover a FeasOpt MIN_SUM para `feasOptMinSumByLP` e usá-la nos dois backends. *Pronto quando:* `highsmodel_test` completo e `mipstermodel_test` passam.
4. **M3, integração.** `solver=highs` em `main.cpp`, comparação com `CPXModel`, fumaça ponta a ponta, documentação. *Pronto quando:* os três níveis de teste passam.
5. **M4, presolve MIP (fora desta release).** `presolve()`/`getPresolvedLp()`/`postsolve()`, mais `canCrush()` em `MIPModelI` para o FP não presolver quando recebe ponto inicial. Só vale a pena se os testes do M3 mostrarem que o HiGHS sem presolve fica muito atrás do CPLEX com presolve.

## Estado da implementação (2026-12-05)

M0–M3 implementados no branch `feature/highs-interface`, com HiGHS 1.16.0 via vcpkg, MSVC 2022 e CPLEX Community 22.2:

- `highsmodel_test`: 178/178 verificações, incluindo a comparação campo a campo com `CPXModel` em seis modelos. `mipstermodel_test` continua 166/166 depois da refatoração compartilhada (`rowbounds.h`, `feasopt_lp.h`).
- Fumaça ponta a ponta: 8 instâncias pequenas do MIPLIB 2017 (pk1, mas74, mas76, markshare_4_0, gen-ip054, gen-ip002, neos-3046615-murg, p200x1188c) × config1 (FP), config10 (KP), config26 (KP+submip), config18 (solver), com `solver=highs`, seed 0 e 30 s. As 32 execuções acharam solução e passaram na dupla checagem de viabilidade de `main.cpp`. Com FP, mas74, mas76 e gen-ip002 chegam ao mesmo valor que o CPLEX.

Linux (2026-12-05), GCC 15.2, CPLEX 22.1.1 completo, HiGHS 1.16.0 compilado do fonte (estático, sem HiPO, em `~/opt/highs-1.16.0`; o pacote do Ubuntu 26.04 é a 1.12, abaixo do mínimo):

- Build sem warnings no código novo: com `-Wall -Wextra`, o único aviso no código novo era um `else` ambíguo em `HiGHSModel::readModel()` (lógica correta), corrigido com chaves.
- `highsmodel_test`: 178/178, incluindo a comparação com `CPXModel`.
- Fumaça: as mesmas 32 execuções do Windows (8 instâncias × config1/10/26/18, seed 0, 30 s) acham solução e passam na dupla checagem. Mais 68 execuções nas 17 instâncias do golden set (mesmas 4 configs, seed 1, 60 s), em que o KP de fato abre buckets: todas terminam sem erro, e toda solução encontrada passa na dupla checagem; 56 acham solução. As falhas antes do limite de tempo esgotam o mesmo orçamento de iterações que no CPLEX (2000 do FP, 500 com `submip`); enlight_hard (FP e KP) e neos-3024952-loue (KP+submip) falham também com `solver=cpx`.
- Regressão: golden set regravado em 8660efd9 (o do `main`, commit 108ab4fd) e `verify.sh` com `solver=cpx`: 189/189 idênticos.
- MIPster 0.3.12 (tarball Linux da release, em `~/opt/mipster-0.3.12`): `mipstermodel_test` 166/166, incluindo a comparação com `CPXModel`, e as 32 execuções da fumaça com `solver=mipster` acham solução e passam na dupla checagem. O tarball traz o runtime do GCC 11 ao lado de `libmipster.so`; linkar esse diretório punha o `libstdc++` antigo no RUNPATH do `kp`, que não iniciava (`GLIBCXX_3.4.30 not found`). `FindMIPSTER.cmake` agora linka por um diretório de symlinks sem `libstdc++`/`libgcc_s` (`build/mipster-libs`).
- Branch rebaseado sobre o `main` (squash de #11 e #12, Feasibility Jump incluído): `heuristic_interface_test` 151/151, os três testes acima repetidos, e `verify.sh` com `solver=cpx` de novo 189/189 idênticos.

## Riscos

| Risco | Efeito | Mitigação |
| --- | --- | --- |
| `time_limit` acumulado na vida do objeto `Highs` (confirmado) | O FP pararia cedo demais em runs longos | Corrigido: `time_limit = getRunTime() + limite`, coberto pelo teste |
| Warm start perdido entre `run()` | LPs do FP muito mais lentos que no CPLEX | Medir iterações simplex por LP no M1; se preciso, `setBasis(getBasis())` explícito |
| Sinal de `col_dual` em maximização diferente do CPLEX | Ordem errada de variáveis na construção do kernel | Comparação com `CPXModel` na Parte 2 do teste |
| Versões diferentes entre Windows (vcpkg 1.16.0) e Linux | Resultados não comparáveis entre máquinas | Instalar a mesma versão no Linux, ou atualizar o *baseline* do vcpkg |
| Pool de threads global do HiGHS | `Threads` ignorado após o primeiro `run()` | Garantir que `main.cpp` define `Threads` antes de qualquer solve (já é assim) |
| Sem presolve MIP no v1 | Desempenho pior que o CPLEX nas instâncias grandes | Registrado como limitação; M4 se necessário |

## Decisões (2026-12-05)

| # | Tema | Decisão |
| --- | --- | --- |
| 1 | Tolerâncias | Manter os padrões do HiGHS (viabilidade 1e-7, integralidade 1e-6). Alinhar com o CPLEX mudaria a trajetória do FP. |
| 2 | `Emphasis=1` | Mapear para `mip_heuristic_effort=0.3` (padrão 0.05). |
| 3 | Kernel repair | Só a reformulação em LP compartilhada (`feasOptMinSumByLP`); `feasibilityRelaxation()` não é usada. |
| 4 | HiPO | Build sem HiPO: licença MIT. O FP usa quase só simplex. |
| 5 | Presolve MIP (M4) | Fora desta release; só entra se o M3 mostrar diferença grande para o CPLEX com presolve. |
| 6 | Solver padrão | Não muda: `method=solver` sem `solver=` usa MIPster, senão CPLEX. |

## Fontes

- [HiGHS releases (GitHub)](https://github.com/ERGO-Code/HiGHS/releases)
- [HiGHS: opções](https://ergo-code.github.io/HiGHS/dev/options/definitions/)
- [HiGHS: callbacks](https://ergo-code.github.io/HiGHS/dev/callbacks/)
- [HiGHS: HighsInfo](https://ergo-code.github.io/HiGHS/dev/structures/structs/HighsInfo/)
- [HiGHS: enums](https://ergo-code.github.io/HiGHS/dev/structures/enums/)
- [HiGHS: recursos adicionais (presolve/postsolve)](https://ergo-code.github.io/HiGHS/dev/guide/further/)
- [HiGHS Newsletter 26.0](https://highs.dev/assets/HiGHS_Newsletter_26_0.pdf)
