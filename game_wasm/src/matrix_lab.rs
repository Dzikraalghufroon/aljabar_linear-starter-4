pub const EPS: f64 = 1e-6;

fn rref(rows: &mut [Vec<f64>], pivot_limit: usize) -> Vec<usize> {
    let row_count = rows.len();
    if row_count == 0 {
        return Vec::new();
    }
    let col_count = rows[0].len();
    let limit = pivot_limit.min(col_count);
    let mut pivots = Vec::new();
    let mut pivot_row = 0;
    for col in 0..limit {
        if pivot_row >= row_count {
            break;
        }
        let mut best = pivot_row;
        for r in pivot_row + 1..row_count {
            if rows[r][col].abs() > rows[best][col].abs() {
                best = r;
            }
        }
        if rows[best][col].abs() <= EPS {
            continue;
        }
        rows.swap(pivot_row, best);
        let pivot = rows[pivot_row][col];
        for value in rows[pivot_row].iter_mut() {
            *value /= pivot;
        }
        for r in 0..row_count {
            if r == pivot_row {
                continue;
            }
            let factor = rows[r][col];
            if factor.abs() <= EPS {
                continue;
            }
            for c in 0..col_count {
                rows[r][c] -= factor * rows[pivot_row][c];
            }
        }
        pivots.push(col);
        pivot_row += 1;
    }
    pivots
}

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}
#[derive(Clone, Debug, PartialEq)]
pub enum NonHomogenSolution {
    Unique(Vec<f64>),
    Infinite,
    Inconsistent,
}
#[derive(Clone, Debug, PartialEq)]
pub enum HomogenSolution {
    TrivialOnly,
    NonTrivial(Vec<f64>),
}

impl Matrix {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> Self {
        assert_eq!(rows.checked_mul(cols), Some(data.len()));
        Self { rows, cols, data }
    }
    pub fn get(&self, row: usize, col: usize) -> f64 {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col]
    }
    pub fn set(&mut self, row: usize, col: usize, value: f64) {
        assert!(row < self.rows && col < self.cols);
        self.data[row * self.cols + col] = value;
    }
    pub fn multiply(&self, rhs: &Matrix) -> Option<Matrix> {
        if self.cols != rhs.rows {
            return None;
        }
        let mut data = vec![0.0; self.rows * rhs.cols];
        for i in 0..self.rows {
            for k in 0..self.cols {
                let a = self.get(i, k);
                for j in 0..rhs.cols {
                    data[i * rhs.cols + j] += a * rhs.get(k, j);
                }
            }
        }
        Some(Matrix::new(self.rows, rhs.cols, data))
    }
    pub fn transpose(&self) -> Matrix {
        let mut data = vec![0.0; self.rows * self.cols];
        for i in 0..self.rows {
            for j in 0..self.cols {
                data[j * self.rows + i] = self.get(i, j);
            }
        }
        Matrix::new(self.cols, self.rows, data)
    }
    pub fn det_obe(&self) -> Option<f64> {
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let mut a = self.data.clone();
        let mut sign = 1.0;

        for col in 0..n {
            let mut pivot_row = col;
            let mut max_abs = a[col * n + col].abs();
            for r in (col + 1)..n {
                let val = a[r * n + col].abs();
                if val > max_abs {
                    max_abs = val;
                    pivot_row = r;
                }
            }
            if max_abs <= EPS {
                return Some(0.0);
            }
            if pivot_row != col {
                for c in col..n {
                    a.swap(col * n + c, pivot_row * n + c);
                }
                sign = -sign;
            }
            let pivot = a[col * n + col];
            for r in (col + 1)..n {
                let factor = a[r * n + col] / pivot;
                a[r * n + col] = 0.0;
                for c in (col + 1)..n {
                    a[r * n + c] -= factor * a[col * n + c];
                }
            }
        }

        let mut det = sign;
        for i in 0..n {
            det *= a[i * n + i];
        }
        if det.abs() <= EPS {
            Some(0.0)
        } else {
            Some(det)
        }
    }
    pub fn inverse_gauss_jordan(&self) -> Option<Matrix> {
        if self.rows != self.cols {
            return None;
        }
        let n = self.rows;
        let width = 2 * n;
        let mut aug = vec![0.0; n * width];
        for i in 0..n {
            for j in 0..n {
                aug[i * width + j] = self.get(i, j);
            }
            aug[i * width + (n + i)] = 1.0;
        }

        for col in 0..n {
            let mut pivot_row = col;
            let mut max_abs = aug[col * width + col].abs();
            for r in (col + 1)..n {
                let val = aug[r * width + col].abs();
                if val > max_abs {
                    max_abs = val;
                    pivot_row = r;
                }
            }
            if max_abs <= EPS {
                return None;
            }
            if pivot_row != col {
                for c in 0..width {
                    aug.swap(col * width + c, pivot_row * width + c);
                }
            }
            let pivot = aug[col * width + col];
            for c in 0..width {
                aug[col * width + c] /= pivot;
            }
            for r in 0..n {
                if r == col {
                    continue;
                }
                let factor = aug[r * width + col];
                if factor.abs() > 0.0 {
                    for c in 0..width {
                        aug[r * width + c] -= factor * aug[col * width + c];
                    }
                }
            }
        }

        let mut inv_data = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                inv_data[i * n + j] = aug[i * width + (n + j)];
            }
        }
        Some(Matrix::new(n, n, inv_data))
    }
    pub fn rank_and_nullity(&self) -> (usize, usize) {
        let mut rows: Vec<Vec<f64>> = (0..self.rows)
            .map(|r| (0..self.cols).map(|c| self.get(r, c)).collect())
            .collect();
        let pivots = rref(&mut rows, self.cols);
        let rank = pivots.len();
        (rank, self.cols - rank)
    }
}

pub fn solve_spl_non_homogen(a: &Matrix, b: &[f64]) -> NonHomogenSolution {
    if b.len() != a.rows {
        return NonHomogenSolution::Inconsistent;
    }
    let mut rows: Vec<Vec<f64>> = (0..a.rows)
        .map(|r| {
            let mut row: Vec<f64> = (0..a.cols).map(|c| a.get(r, c)).collect();
            row.push(b[r]);
            row
        })
        .collect();
    let pivots = rref(&mut rows, a.cols + 1);
    if pivots.last() == Some(&a.cols) {
        return NonHomogenSolution::Inconsistent;
    }
    if pivots.len() < a.cols {
        return NonHomogenSolution::Infinite;
    }
    let mut x = vec![0.0; a.cols];
    for (r, &col) in pivots.iter().enumerate() {
        x[col] = rows[r][a.cols];
    }
    NonHomogenSolution::Unique(x)
}
pub fn solve_spl_homogen(a: &Matrix) -> HomogenSolution {
    let mut rows: Vec<Vec<f64>> = (0..a.rows)
        .map(|r| (0..a.cols).map(|c| a.get(r, c)).collect())
        .collect();
    let pivots = rref(&mut rows, a.cols);
    if pivots.len() == a.cols {
        return HomogenSolution::TrivialOnly;
    }
    let free = (0..a.cols).find(|c| !pivots.contains(c)).unwrap_or(0);
    let mut v = vec![0.0; a.cols];
    v[free] = 1.0;
    for (r, &col) in pivots.iter().enumerate() {
        v[col] = -rows[r][free];
    }
    HomogenSolution::NonTrivial(v)
}
pub fn cross_product_3d(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[cfg(test)]
mod tests;
