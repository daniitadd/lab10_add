using System;
using System.Globalization;
using System.Windows.Forms;

namespace lab_10
{
    public partial class Form1 : Form
    {
        int N;
        double q = 1e-6; // для чисельного Якобі

        double[,] Ja;   // матриця Якобі (N x N)
        double[] X;     // поточний вектор (0-based)
        double[] F;     // F(X)
        double[] Dx;    // приріст
        double[] Fp;    // проміжний вектор для чисельного Якобі

        public Form1()
        {
            InitializeComponent();
            numericUpDown1.Minimum = 1;
            numericUpDown1.Maximum = 20;
            numericUpDown1.Value = 3;
            InitSystem();
        }

        private void InitSystem()
        {
            N = (int)numericUpDown1.Value;

            Ja = new double[N, N];
            X = new double[N];
            F = new double[N];
            Dx = new double[N];
            Fp = new double[N];

            ConfigureGrid(dataGridView1, true);
            ConfigureGrid(dataGridView2, false);

            dataGridView1.RowCount = N;
            dataGridView1.ColumnCount = 1;
            dataGridView1.Columns[0].HeaderText = "X0";

            dataGridView2.RowCount = N;
            dataGridView2.ColumnCount = 1;
            dataGridView2.Columns[0].HeaderText = "X*";

            for (int i = 0; i < N; i++)
            {
                dataGridView1[0, i].Value = "";
                dataGridView2[0, i].Value = "";
            }

            textBox1.Text = ""; // Eps
            textBox2.Text = ""; // KMax
            textBox3.Text = ""; // N_iter (заповнюється після розв'язання)
        }

        private void ConfigureGrid(DataGridView grid, bool editable)
        {
            grid.AllowUserToAddRows = false;
            grid.RowHeadersVisible = false;
            grid.ColumnHeadersVisible = false;
            grid.AutoSizeColumnsMode = DataGridViewAutoSizeColumnsMode.Fill;
            grid.ReadOnly = !editable;
            grid.SelectionMode = DataGridViewSelectionMode.CellSelect;
            grid.MultiSelect = false;
        }

        private void numericUpDown1_ValueChanged(object sender, EventArgs e)
        {
            InitSystem();
        }

        // --------------------------------------------------------------
        //  Функції системи (як у методичці) -- реалізовані для N=3
        // --------------------------------------------------------------
        private void FM(double[] Xvec, double[] Fout)
        {
            // Якщо N != 3, повертаємо нулі (бо тестова система в методичці - для N=3)
            if (N != 3)
            {
                for (int i = 0; i < N; i++) Fout[i] = 0.0;
                return;
            }

            // 0-based індексація у коді (в методичці 1-based)
            Fout[0] = Xvec[0] + Math.Exp(Xvec[0] - 1.0) + (Xvec[1] + Xvec[2]) * (Xvec[1] + Xvec[2]) - 27.0;
            Fout[1] = Xvec[0] * Math.Exp(Xvec[1] - 2.0) + Xvec[2] * Xvec[2] - 10.0;
            Fout[2] = Xvec[2] + Math.Sin(Xvec[1] - 2.0) + Xvec[1] * Xvec[1] - 7.0;
        }

        // --------------------------------------------------------------
        //  Чисельне обчислення Якобі (центральне або пряме відрізняється, тут - прямий)
        // --------------------------------------------------------------
        private void Jacob(double[] Xvec)
        {
            FM(Xvec, F);

            for (int j = 0; j < N; j++)
            {
                double old = Xvec[j];
                Xvec[j] = old + q;
                FM(Xvec, Fp);

                for (int i = 0; i < N; i++)
                {
                    Ja[i, j] = (Fp[i] - F[i]) / q;
                }

                Xvec[j] = old;
            }
        }

        // --------------------------------------------------------------
        //  Гаус (використовується для класичного Ньютона)
        //  Приймає квадратну матрицю A (n x n), вектор B (n), і заповнює X (n)
        //  модифікує копії, а не оригінал, тому передавайте Clone()
        // --------------------------------------------------------------
        private void Gauss(double[,] A, double[] B, double[] Xout)
        {
            int n = B.Length;

            for (int k = 0; k < n - 1; k++)
            {
                // частковий pivoting для стабільності (шукаємо максимальний по модулю рядок)
                int piv = k;
                double maxv = Math.Abs(A[k, k]);
                for (int r = k + 1; r < n; r++)
                    if (Math.Abs(A[r, k]) > maxv)
                    {
                        maxv = Math.Abs(A[r, k]);
                        piv = r;
                    }

                if (Math.Abs(maxv) < 1e-15)
                {
                    MessageBox.Show("Матриця вироджена під час Гаусса.");
                    return;
                }

                if (piv != k)
                {
                    // міняємо рядки A
                    for (int c = k; c < n; c++)
                    {
                        double tmp = A[k, c];
                        A[k, c] = A[piv, c];
                        A[piv, c] = tmp;
                    }
                    // міняємо елементи B
                    double tb = B[k]; B[k] = B[piv]; B[piv] = tb;
                }

                for (int i = k + 1; i < n; i++)
                {
                    double r = A[i, k] / A[k, k];
                    for (int j = k; j < n; j++)
                        A[i, j] -= r * A[k, j];
                    B[i] -= r * B[k];
                }
            }

            // зворотній хід
            for (int i = n - 1; i >= 0; i--)
            {
                double s = 0;
                for (int j = i + 1; j < n; j++)
                    s += A[i, j] * Xout[j];
                Xout[i] = (B[i] - s) / A[i, i];
            }
        }

        // --------------------------------------------------------------
        //  LU-розклад з частковим вибором головного елементу (pivoting)
        //  Повертає компактне LU в одному масиві (L без діагоналі)
        //  perm[] — перестановочний масив рядків
        // --------------------------------------------------------------
        private void LUDecompose(double[,] A, out double[,] LU, out int[] perm, out bool success)
        {
            int n = A.GetLength(0);
            LU = new double[n, n];
            perm = new int[n];
            success = true;

            // копіюємо
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    LU[i, j] = A[i, j];

            for (int i = 0; i < n; i++) perm[i] = i;

            for (int k = 0; k < n; k++)
            {
                // пошук pivot (максимум у стовпці k серед рядків k..n-1)
                int piv = k;
                double maxv = Math.Abs(LU[k, k]);
                for (int i = k + 1; i < n; i++)
                {
                    double val = Math.Abs(LU[i, k]);
                    if (val > maxv)
                    {
                        maxv = val;
                        piv = i;
                    }
                }

                if (maxv < 1e-15)
                {
                    success = false;
                    return;
                }

                if (piv != k)
                {
                    // міняємо рядки в LU
                    for (int j = 0; j < n; j++)
                    {
                        double tmp = LU[k, j];
                        LU[k, j] = LU[piv, j];
                        LU[piv, j] = tmp;
                    }
                    // міняємо perm
                    int t = perm[k]; perm[k] = perm[piv]; perm[piv] = t;
                }

                // Doolittle
                for (int i = k + 1; i < n; i++)
                {
                    LU[i, k] /= LU[k, k];
                    for (int j = k + 1; j < n; j++)
                        LU[i, j] -= LU[i, k] * LU[k, j];
                }
            }
        }

        // --------------------------------------------------------------
        //  Розв'язок системи LU * x = b, де LU — компактна матриця (L + U),
        //  perm — перестановка рядків, виконана під час декомпозиції.
        //  Результат у x (масив довжини n).
        // --------------------------------------------------------------
        private void SolveWithLU(double[,] LU, int[] perm, double[] b, double[] x)
        {
            int n = b.Length;
            double[] y = new double[n];
            double[] bb = new double[n];

            // застосувати перестановку perm до b: bb[i] = b[perm[i]]
            for (int i = 0; i < n; i++) bb[i] = b[perm[i]];

            // forward: L * y = bb, L має 1 на діагоналі, L[i,j] = LU[i,j] для j < i
            for (int i = 0; i < n; i++)
            {
                double s = bb[i];
                for (int j = 0; j < i; j++)
                    s -= LU[i, j] * y[j];
                y[i] = s; // /1
            }

            // backward: U * x = y, U[i,i] = LU[i,i], U[i,j] = LU[i,j] для j>=i
            for (int i = n - 1; i >= 0; i--)
            {
                double s = y[i];
                for (int j = i + 1; j < n; j++)
                    s -= LU[i, j] * x[j];
                x[i] = s / LU[i, i];
            }
        }

        // --------------------------------------------------------------
        //  КЛАСИЧНИЙ НЬЮТОН (обчислення Якобі кожну ітерацію)
        //  Кнопка "Розвʼязати" (button2) залишена для цього методу
        // --------------------------------------------------------------
        private void button2_Click(object sender, EventArgs e)
        {
            // Перевірки полів
            if (!double.TryParse(textBox1.Text.Replace(",", "."), NumberStyles.Float, CultureInfo.InvariantCulture, out double Eps))
            {
                MessageBox.Show("Невірний формат Eps!");
                return;
            }
            if (!int.TryParse(textBox2.Text, out int KMax))
            {
                MessageBox.Show("Невірний формат KMax!");
                return;
            }

            for (int i = 0; i < N; i++)
            {
                if (!double.TryParse(dataGridView1[0, i].Value?.ToString().Replace(",", "."),
                    NumberStyles.Float, CultureInfo.InvariantCulture, out X[i]))
                {
                    MessageBox.Show($"Невірне значення X0[{i + 1}]!");
                    return;
                }
            }

            // Ітерації класичного Ньютона
            for (int k = 1; k <= KMax; k++)
            {
                FM(X, F);
                Jacob(X);

                double[,] A = (double[,])Ja.Clone();
                double[] B = (double[])F.Clone();
                Array.Clear(Dx, 0, N);

                Gauss(A, B, Dx);

                double dxmax = 0;
                for (int i = 0; i < N; i++)
                {
                    X[i] -= Dx[i];
                    dxmax = Math.Max(dxmax, Math.Abs(Dx[i]));
                }

                if (dxmax < Eps)
                {
                    for (int i = 0; i < N; i++)
                        dataGridView2[0, i].Value = X[i].ToString("G15");

                    textBox3.Text = k.ToString();
                    MessageBox.Show($"Класичний Ньютона: рішення знайдено за {k} ітерацій.");
                    return;
                }
            }

            MessageBox.Show("Класичний Ньютона: збіжність не досягнута.");
        }

        // --------------------------------------------------------------
        //  NEWTON-RAPHSON (фіксований Якобі на X0 + LU-розклад)
        //  Кнопка button5 запускає цю реалізацію
        // --------------------------------------------------------------
        private void button5_Click(object sender, EventArgs e)
        {
            // Перевірки полів
            if (!double.TryParse(textBox1.Text.Replace(",", "."), NumberStyles.Float, CultureInfo.InvariantCulture, out double Eps))
            {
                MessageBox.Show("Невірний формат Eps!");
                return;
            }
            if (!int.TryParse(textBox2.Text, out int KMax))
            {
                MessageBox.Show("Невірний формат KMax!");
                return;
            }

            double[] X0 = new double[N];
            for (int i = 0; i < N; i++)
            {
                if (!double.TryParse(dataGridView1[0, i].Value?.ToString().Replace(",", "."),
                    NumberStyles.Float, CultureInfo.InvariantCulture, out X0[i]))
                {
                    MessageBox.Show($"Невірне значення X0[{i + 1}]!");
                    return;
                }
            }

            // Копіюємо початкові умови у робочий X (щоб можна було використовувати UI після запуску)
            for (int i = 0; i < N; i++) X[i] = X0[i];

            // обчислити Якобі в X0 один раз
            Jacob(X0);
            double[,] J0 = (double[,])Ja.Clone();

            // LU розклад J0
            LUDecompose(J0, out double[,] LU, out int[] perm, out bool success);
            if (!success)
            {
                MessageBox.Show("LU-розклад не вдався (матриця вироджена).");
                return;
            }

            // Ітерації: вирішуємо J0 * Dx = F(X^k) за допомогою LU
            for (int k = 1; k <= KMax; k++)
            {
                FM(X, F);

                double[] B = (double[])F.Clone();
                Array.Clear(Dx, 0, N);

                // розв'язати J0 * Dx = F за допомогою LU
                SolveWithLU(LU, perm, B, Dx);

                double dxmax = 0;
                for (int i = 0; i < N; i++)
                {
                    X[i] -= Dx[i];
                    dxmax = Math.Max(dxmax, Math.Abs(Dx[i]));
                }

                if (dxmax < Eps)
                {
                    for (int i = 0; i < N; i++)
                        dataGridView2[0, i].Value = X[i].ToString("G15");

                    textBox3.Text = k.ToString();
                    MessageBox.Show($"Ньютон-Рафсон (фіксований Якобі): рішення знайдено за {k} ітерацій.");
                    return;
                }
            }

            MessageBox.Show("Ньютон-Рафсон: збіжність не досягнута.");
        }

        private void button3_Click(object sender, EventArgs e)
        {
            InitSystem();
        }

        private void button4_Click(object sender, EventArgs e)
        {
            Close();
        }
    }
}
