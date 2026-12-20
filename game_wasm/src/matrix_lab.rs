pub const EPS: f64 = 1e-6;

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
        todo!("Tentukan rank dan dimensi kernel.")
    }
}

pub fn solve_spl_non_homogen(_a: &Matrix, _b: &[f64]) -> NonHomogenSolution {
    todo!("Bedakan solusi unik, tak hingga, dan sistem tidak konsisten.")
}
pub fn solve_spl_homogen(_a: &Matrix) -> HomogenSolution {
    todo!("Jika ada variabel bebas, kembalikan satu vektor kernel bukan nol.")
}
pub fn cross_product_3d(_a: [f64; 3], _b: [f64; 3]) -> [f64; 3] {
    todo!("Hitung hasil kali silang dengan kaidah tangan kanan.")
}

#[cfg(test)]
mod tests;
