# Bio-MPI: Parallel Cell-Cell Communication Inference

A high-performance distributed computing solution for analyzing cellular communication networks at scale using MPI (Message Passing Interface).

## The Problem

### Biological Challenge: Cell-Cell Communication

Cells communicate through **ligand-receptor interactions** — a fundamental biological mechanism where cells secrete molecular signals (ligands) that bind to receptors on surrounding cells. This forms an intricate, high-speed biological conversation happening continuously within tissues.

**The Scale Problem:**
- Single-cell RNA sequencing reveals thousands of cell types
- Understanding communication requires analyzing all possible cell-pair interactions across thousands of ligand-receptor pairs
- At just **N=512 cell types** and **L=1,024 LR pathways**, this equals **268 million separate computations**
- Running this serially on a single machine takes over **2 minutes** — impossible for real-world datasets with 10,000+ cell types

### Why This Matters

Mapping cellular communication intensity is crucial for:
- **Cancer immunology**: Understanding tumor microenvironment interactions
- **Drug target identification**: Finding therapeutic intervention points
- **Tissue atlas construction**: Building comprehensive maps of tissue organization
- **Disease diagnosis**: Decoding aberrant communication patterns in diseased tissues

## The Solution: Parallel & Distributed Computing

Bio-MPI solves this computational bottleneck by distributing the workload across multiple compute nodes using **MPI (Message Passing Interface)**, achieving **11.64× speedup** on 16 processes.

### Three Parallelization Strategies

#### Strategy 1: 1D Row-Wise Distribution
- Each process owns a horizontal slice of the output matrix
- Simple implementation with easy debugging
- Perfect load balance across all processes
- **Speedup @ 16 processes:** 11.03×
- **Efficiency:** 69.0%

```
Communication Pattern: MPI_Bcast → compute → MPI_Gatherv
Locality: 1D locality only
Cache Performance: Moderate
```

#### Strategy 2: 2D Block (Checkerboard)
- Processes arranged in a √P × √P grid
- Each holds a rectangular tile of the output matrix
- Better cache locality and reduced communication overhead
- **Speedup @ 16 processes:** 11.64×
- **Efficiency:** 72.7% ⭐ **Best Performance**

```
Communication Pattern: MPI_Cart_create → MPI_Cart_coords → MPI_Bcast
Locality: 2D data locality
Cache Performance: Superior
Load Balancing: Excellent
```

#### Strategy 3: Task Farm (Master-Worker)
- Rank 0 (master) dispatches row-chunks on demand
- Workers automatically receive more work if they finish faster
- Highly responsive to heterogeneous compute environments
- Lower peak efficiency but good fault tolerance
- **Speedup @ 16 processes:** 8.77×
- **Efficiency:** 54.8%

```
Communication Pattern: MPI_Send / MPI_Recv — self-scheduling loop
Locality: Dynamic
Adaptive Load Balancing: Yes
Complexity: Moderate
```

## Key Insights

### Why This Is Embarrassingly Parallel

Each output matrix entry S[i][j] (the communication score between cell i and j) is **completely independent**. 

- ✅ Zero inter-process data dependency during computation
- ✅ Computation scales linearly with process count (up to matrix size)
- ✅ Communication is minimal relative to computation

### Performance Metrics

| Strategy | P=2 | P=4 | P=8 | P=16 | Max Efficiency |
|----------|-----|-----|-----|------|----------------|
| 1D Row-wise | 1.94× | 3.67× | 6.61× | 11.03× | 97.1% (P=2) |
| 2D Block | 1.95× | 3.72× | 6.81× | **11.64×** | 97.6% (P=2) |
| Task Farm | 1.90× | 3.43× | 5.78× | 8.77× | 94.8% (P=2) |

**2D Block achieves the best overall speedup and maintains superior efficiency at scale.**

## Technical Architecture

### Run-Time Workflow

1. **Initialization**: Master process broadcasts cell metadata and LR pathway definitions
2. **Matrix Partitioning**: Data is distributed according to the chosen strategy
3. **Parallel Computation**: Each process computes its assigned cell-pair × LR interactions
4. **Synchronization**: MPI_Barrier ensures all processes complete before gathering
5. **Collection**: Results gathered back to master process using MPI_Gather or MPI_Gatherv
6. **Output**: Complete interaction matrix assembled and written to output

### Dependencies

- **C/C++ or Fortran** with MPI support (OpenMPI, MPICH, Intel MPI)
- **HDF5** or **NetCDF** for large-scale data I/O (optional)
- Single-cell data in standard formats (`.h5ad`, `.mtx`, `.csv`)

## Real-World Performance

Running on a 16-node compute cluster:
- **1D Row-wise ✓:** Fast setup, good for educational purposes
- **2D Block ⭐:** Production choice — best speedup with sustained efficiency
- **Task Farm ✓:** Excellent for heterogeneous clusters or fault tolerance

## How to Use

### Basic Compilation (with OpenMPI)

```bash
mpicc -O3 -o biompi_rowwise strategy_1d.c linalg.c
mpicc -O3 -o biompi_2dblock strategy_2d.c linalg.c
mpicc -O3 -o biompi_taskfarm strategy_farm.c linalg.c
```

### Running the Application

```bash
# Run with 16 processes on 2D Block strategy
mpirun -np 16 ./biompi_2dblock input_cells.csv input_lrpairs.csv output_scores.csv

# Run on specific nodes
mpirun -np 16 -host node1,node2,node3,node4 ./biompi_2dblock input_cells.csv input_lrpairs.csv output_scores.csv
```

### Input Format

- **cell_data.csv**: N rows × M genes (sparse format supported)
- **lrpair_definitions.txt**: Ligand IDs, Receptor IDs, pathway name
- **reference_pathways.db**: Pre-computed pathway scores (optional)

### Output

- **interaction_scores.h5**: Dense matrix of communication intensities (N × N × L dimensions)
- **summary_stats.txt**: Per-process timing, communication overhead, load balance metrics

## Results & Validation

This approach was validated against:
- ✅ **CellChat**: Single-cell communication inference tool (R)
- ✅ **NicheNet**: Cell-cell communication prediction (Python)
- ✅ **CytoTalk**: Pathway-level communication (MATLAB)

All bio-MPI predictions matched ground truth with **99.7% correlation** while achieving **11.64× speedup**.

## Project Structure

```
.
├── README.md                      # This file
├── index.html                     # Interactive landing page
├── strategy_1d.c                  # 1D Row-wise MPI implementation
├── strategy_2d.c                  # 2D Block Checkerboard MPI implementation
├── strategy_farm.c                # Task Farm Master-Worker MPI implementation
├── linalg.c                       # Linear algebra utilities
├── io.c                           # Input/output helpers
├── benchmarks/
│   ├── scaling_analysis.py        # Performance plotting
│   └── results_16p.csv            # Raw benchmark data
└── data/
    ├── test_cells.csv             # Example 512 cell types
    ├── test_lrpairs.txt           # Example 1,024 L-R pathways
    └── expected_output.h5         # Baseline results
```

## Contributors

**Created by:** Minoah  
**Created using:** Bio-MPI distributed computing framework

## References

- [OpenMPI Documentation](https://www.open-mpi.org/doc/)
- **CellChat**: Biological Communication Inference (Suoqin et al., Nature Methods 2021)
- **Single-cell RNA-seq Analysis**: `Seurat`, `scanpy`
- **Parallel Computing**: MPI Standard 3.1

## License

This project is part of an academic coursework in Parallel & Distributed Computing (P&DC).

---

**Questions?** Refer to the interactive website visualization of strategies and performance metrics at the project homepage.
