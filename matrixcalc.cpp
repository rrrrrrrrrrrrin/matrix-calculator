#include <iostream>
#include <fstream>
#include <cstring>  // For strcmp()
#include <iomanip>

double** readMatrix(const char* filename, int& N, int& M) {
    std::ifstream F(filename);
    if (!F.is_open()) {
        std::cout << "Cannot open file " << filename << std::endl;
        return nullptr;
    }
    int n;
    int m;
    F >> n >> m;
    N = n;
    M = m;

    double** matrix = new double* [N];
    for (int i = 0; i < N; ++i) {
        matrix[i] = new double[M];
    }

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < M; ++j) {
            F >> matrix[i][j];
        }
    }
    return matrix;
}

void print(double** matrix, int N, int M) {
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < M; ++j) {
            std::cout << std::setw(3) << matrix[i][j] << ' ';
        }
        std::cout << '\n';
    }
    std::cout << '\n';
}

double determinant(double** Mat, int N) {

    double** matrix = new double* [N];
    for (int i = 0; i < N; ++i) {
        matrix[i] = new double[N];
    }

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            matrix[i][j] = Mat[i][j];
        }
    }

    double det = 1.0;

    for (int i = 0; i < N; ++i) {
        int maxRow = i;

        for (int j = i + 1; j < N; ++j) {
            if (std::abs(matrix[j][i]) > std::abs(matrix[maxRow][i])) {
                maxRow = j;
            }
        }

        if (i != maxRow) {
            std::swap(matrix[i], matrix[maxRow]);
            det *= -1.0;
        }

        double pivot = matrix[i][i];

        if (std::abs(pivot) < 1e-9) {
            for (int k = 0; k < N; ++k) {
                delete[] matrix[k];
            }
            delete[] matrix;
            return 0.0;
        }

        det *= pivot;

        for (int j = i + 1; j < N; ++j)
        {
            double factor = matrix[j][i] / pivot;

            for (int k = i; k < N; ++k)
            {
                matrix[j][k] -= factor * matrix[i][k];
            }
        }
    }

    for (int k = 0; k < N; ++k) {
        delete[] matrix[k];
    }
    delete[] matrix;

    return det;
}

void writeDet(const char* filename, double det, bool err = false) {
    std::ofstream F(filename);
    if (!F.is_open()) {
        std::cout << "Cannot open file " << filename << std::endl;
        return;
    }

    if (!err) {
        F << det;
    }
    else {
        F << "error";
    }
}

double** inverse(double** Mat, int N, int M, int& err) {
    if (N != M) {
        err = 1;
        return nullptr;
    }
    double det = determinant(Mat, N);

    if (std::abs(det) < 1e-9) {  // double
        err = 2;
        return nullptr;
    }

    double** aug = new double* [N];
    for (int i = 0; i < N; ++i) {
        aug[i] = new double[static_cast<unsigned long>(2 * N)];
    }

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            aug[i][j] = Mat[i][j];
        }
    }

    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (i == j) {  // main diag
                aug[i][j + N] = 1;
            }
            else {
                aug[i][j + N] = 0;
            }
        }
    }

    for (int i = 0; i < N; ++i) {
        int maxRow = i;
        for (int j = i + 1; j < N; ++j) {
            if (std::abs(aug[j][i]) > std::abs(aug[maxRow][i])) {
                maxRow = j;
            }
        }

        if (maxRow != i) {
            for (int j = 0; j < 2 * N; ++j) {
                double tmp = aug[i][j];
                aug[i][j] = aug[maxRow][j];
                aug[maxRow][j] = tmp;
            }
        }
        //print(aug, N, 2 * N);
        //std::cout << '\n';

        double pivot = aug[i][i];

        if (std::abs(pivot) < 1e-9) {
            err = 2; // singular
            for (int k = 0; k < N; ++k) {
                delete[] aug[k];
            }
            delete[] aug;

            return nullptr;
        }

        for (int j = 0; j < 2 * N; ++j) {
            aug[i][j] /= pivot;
        }

        for (int j = 0; j < N; ++j) {  // through cols
            if (j != i) {
                double factor = aug[j][i];  // pivot

                for (int k = 0; k < 2 * N; ++k) {
                    aug[j][k] -= factor * aug[i][k];  // zeros
                }
            }
        }
    }

    double** inv = new double* [N];
    for (int i = 0; i < N; ++i) {
        inv[i] = new double[N];
    }
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            inv[i][j] = aug[i][j + N];
        }
    }

    for (int k = 0; k < N; ++k) {
        delete[] aug[k];
    }
    delete[] aug;

    return inv;
}

void writeInv(const char* filename, double** inv, int N, int err) {
    std::ofstream F(filename);
    if (!F.is_open()) {
        std::cout << "Cannot open file " << filename << std::endl;
        return;
    }

    if (err == 0) {
        F << N << ' ' << N << '\n';
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                F << inv[i][j] << (j < N - 1 ? " " : "");
            }
            F << (i < N - 1 ? "\n" : "");
        }
    }
    else if (err == 1) {
        F << "error";
    }
    else {
        F << "singular";
    }
}



int main(int argc, char* argv[]) {
    if (argc != 4) {
        std::cout << "Use for finding a determinator / inverse matrix:\n";
        std::cout << "\t" << argv[0] << " -det / -inv source_file destination_file" << std::endl;
        return 0;
    }

    double** matrix = nullptr;
    int N = 0;
    int M = 0;

    matrix = readMatrix(argv[2], N, M);

    if (matrix == nullptr) {
        std::cout << "Cannot open file " << argv[2] << std::endl;
        return 0;
    }

    //print(matrix, N, M);

    if (strcmp(argv[1], "-det") == 0) {
        if (N == M) {
            double det = determinant(matrix, N);
            writeDet(argv[3], det);
        }
        else {
            writeDet(argv[3], 0, true);
        }
    }
    else if (strcmp(argv[1], "-inv") == 0) {
        int result = 0;
        double** inv = inverse(matrix, N, M, result);
        writeInv(argv[3], inv, N, result);

        if (inv != nullptr) {
            for (int k = 0; k < N; ++k) {
                delete[] inv[k];
            }
            delete[] inv;
        }
    }
    else {
        std::cout << "Invalid argument\n";

        for (int k = 0; k < N; ++k) {
            delete[] matrix[k];
        }
        delete[] matrix;

        return 0;
    }

    for (int k = 0; k < N; ++k) {
        delete[] matrix[k];
    }
    delete[] matrix;

    return 0;
}
