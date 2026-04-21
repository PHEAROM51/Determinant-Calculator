//  Determinant Project
//
//  Author: PHAL PANHAPHEAROM
//  Date: 4/6/2026
//
//  Check out this website to help you verify your Determinants are calculated correctly
//  https://Matrix.reshish.com/determinant/

#include <iostream>
#include <fstream>
#include <iomanip>
#include <cstdlib>
#include <cmath>
#include <ctime>
#include <new>
#include <type_traits>

using std::cout;
using std::cin;
using std::endl;
using std::setw;
using std::ostream;
using std::ofstream;
using std::is_same;
using std::nothrow;
using std::ios;

// Global Constants and Variables ===========================================================
const int MAX_MATRIX_ROWCOL_SIZE = 12;
const int MAX_NUM_SIZE = 99;
const int MAX_PRECISION = 7;

int  SET_WIDTH;
bool NEGATIVE = true;

// Namespace for Matrix and Determinant classes ==============================================
namespace MatrixDetPhearom {

    // ── Forward declaration so sqMatrix can name det<T> as a friend ========================
        template <typename T> class det;

    //  Part 2 – Matrix class ================================================================
    template <typename T>
    class Matrix {
    protected:
        T*     arr;   // 1-D array storing matrix elements (row-major order) =================
        size_t row;
        size_t col;

        void print2dAs1DArr(ostream& out) const {
            for (size_t i = 0; i < row; i++) {
                for (size_t j = 0; j < col; j++) {
                    out << setw(SET_WIDTH) << arr[i * col + j];
                }
                out << endl;
            }
        }

    public:
        // Default constructor ===============================================================
        Matrix() : arr(nullptr), row(0), col(0) {}
        // Constructor: validates, deep-copies flat input array ==============================
        Matrix(T* flatArr, size_t r, size_t c) {
            // Check correct type of long or double ==========================================
            static_assert(is_same<T, long>::value || is_same<T, double>::value, "Matrix data type must be either Long or Double.");
            //Validate that row and col are >= 1 and <= MAX_MATRIX_ROWCOL_SIZE ===============
            if (r < 1 || r > MAX_MATRIX_ROWCOL_SIZE || c < 1 || c > MAX_MATRIX_ROWCOL_SIZE) {
                cout << "Invalid matrix parameters." << endl;
                exit(-1);
            }
            row = r;
            col = c;

            // Create a deep copy of the input array ==========================================
            // Use new (nothrow) for all dynamic allocations ==================================
            arr = new (nothrow) T[row * col];
            if (!arr) { cout << "Memory allocation failed." << endl; exit(-1); }

            for (size_t i = 0; i < row * col; i++) {
                arr[i] = flatArr[i];
            }
        }

        // Destructor =========================================================================
        ~Matrix() {
            delete[] arr;
            arr = nullptr;
        }

        // print: calls print2dAs1DArr ========================================================
        void print() const { print2dAs1DArr(cout); }

        // operator<<: overload extraction operator ===========================================
        friend ostream& operator<<(ostream& os, const Matrix<T>& m) {
            m.print2dAs1DArr(os);
            return os;
        }
    };

    //  Part 3 – sqMatrix class  (inherits from Matrix) ======================================
    template <typename T>
    class sqMatrix : public Matrix<T> {
    private:
        Matrix<T>* sqMat;   // "Create a variable of type Matrix*" ===========================
        size_t size;

    public:
        // Default constructor ===============================================================
        sqMatrix() : Matrix<T>(nullptr, 0, 0), sqMat(nullptr), size(0) {}
        // Constructor =======================================================================
        sqMatrix(T* arr, size_t sz) : Matrix<T>(arr, sz, sz) {
            // Check correct type of long or double ==========================================
            static_assert(is_same<T, long>::value || is_same<T, double>::value, "Square Matrix data type must be either Long or Double.");
            // Validate that row >= 2 and <= MAX_MATRIX_ROWCOL_SIZE ==========================
            if (sz < 2 || sz > MAX_MATRIX_ROWCOL_SIZE) {
                cout << "Square Matrix is too small - minimum size is 2x2." << endl;
                exit(-1);
            }
            size = sz;

            // Create a deep copy of the input array using Matrix's constructor ===============
            sqMat = new (nothrow) Matrix<T>(arr, sz, sz);
            if (!sqMat) { cout << "Memory allocation failed." << endl; exit(-1); }
        }

        // Destructor =========================================================================
        ~sqMatrix() {
            delete sqMat;
            sqMat = nullptr;
        }

        // Friend declaration for det<T> so it can access sqMat ===============================
        friend class det<T>;
    };

    //  Part 4 – det class ====================================================================
    template <typename T>
    class det {
    private:
        T        determinantValue;          // Storage for calculated determinant =============
        bool     flagDeterminantCalculated; // Track if determinant has been calculated =======
        int      precision;                // Precision setting ================================
        bool     flagProcess;              // Show process flag ================================
        ostream* os;                       // Output stream pointer ============================
        sqMatrix<T>* sqMat;               // The subject matrix ================================

        //  print2dAs1DArr with '|' symbols ===================================================
        void print2dAs1DArr(T** arr2D, size_t sz, ostream& out) const {
            for (size_t i = 0; i < sz; i++) {
                out << "|";
                for (size_t j = 0; j < sz; j++) {
                    out << setw(SET_WIDTH) << arr2D[i][j] << " ";
                }
                out << "|" << endl;
            }
        }
        //  retArr to build minor array for determinantP =======================================
        T** retArr(T** arr2D, int sz, int skipcol) {
            int newSize = sz - 1;
            T** minor = new (nothrow) T*[newSize];
            if (!minor) { cout << "Memory allocation failed." << endl; exit(-1); }
            for (int i = 0; i < newSize; i++) {
                minor[i] = new (nothrow) T[newSize];
                if (!minor[i]) { cout << "Memory allocation failed." << endl; exit(-1); }
            }
            for (int i = 1; i < sz; i++) {      // skip row 0 (expansion row) =================
                int col = 0;
                for (int k = 0; k < sz; k++) {
                    if (k == skipcol) continue;
                    minor[i - 1][col++] = arr2D[i][k];
                }
            }
            return minor;
        }
        //  determinantP: recursive determinant calculation ====================================
        T determinantP(T** arr2D, size_t sz) {
            // Base case: 2x2 ==================================================================
            if (sz == 2) {
                return (arr2D[0][0] * arr2D[1][1]) - (arr2D[0][1] * arr2D[1][0]);
            }

            // Recursive case: expand along first row =========================================
            T detValue = 0;
            for (size_t j = 0; j < sz; j++) {
                // Build the (sz-1)x(sz-1) minor via retArr
                T** minor = retArr(arr2D, (int)sz, (int)j);

                // Show process output ========================================================
                if (flagProcess) {
                    // Print coefficient with sign built in ===================================
                    T coeff = (j % 2 == 0 ? 1 : -1) * arr2D[0][j];
                    *os << setw(SET_WIDTH) << coeff << " *" << endl;
                    print2dAs1DArr(minor, sz - 1, *os);
                    *os << endl;
                }

                T minorDet = determinantP(minor, sz - 1);
                detValue += (j % 2 == 0 ? 1 : -1) * arr2D[0][j] * minorDet;

                // Free the minor =============================================================
                for (size_t i = 0; i < sz - 1; i++) delete[] minor[i];
                delete[] minor;
            }
            return detValue;
        }

        //  showDetProcess ====================================================================
        void showDetProcess(int sz, bool flag) {
            if (!flag) { flagProcess = false; return; }
            if (sz < 5) {
                flagProcess = true;
            } else {
                cout << "Please note that there are " << sz << "!/2 operations." << endl;
                cout << "Are you sure you wish to show the determinant's working out process? (Y/N) " << endl;
                char choice;
                cin >> choice;
                flagProcess = (choice == 'Y' || choice == 'y');
            }
        }
        //  setCalculationPrecision: configures output stream precision and formatting ========
        void setCalculationPrecision(int prec) {
            precision = (prec < 0 || prec > MAX_PRECISION) ? 2 : prec;
            if (is_same<T, double>::value) {
                os->setf(ios::fixed);
                os->setf(ios::showpoint);
                os->precision(precision);
            }
        }

        // Helper: build 2-D temp array from sqMat's 1-D storage ==============================
        T** build2D(int sz) {
            T** arr2D = new (nothrow) T*[sz];
            if (!arr2D) { cout << "Memory allocation failed." << endl; exit(-1); }
            for (int i = 0; i < sz; i++) {
                arr2D[i] = new (nothrow) T[sz];
                if (!arr2D[i]) { cout << "Memory allocation failed." << endl; exit(-1); }
                for (int j = 0; j < sz; j++) {
                    arr2D[i][j] = sqMat->arr[i * sz + j];
                }
            }
            return arr2D;
        }

        // Helper: free 2-D temp array =========================================================
        void free2D(T** arr2D, int sz) {
            for (int i = 0; i < sz; i++) delete[] arr2D[i];
            delete[] arr2D;
        }

    public:
        // Default constructor ================================================================
        det() : determinantValue(0), flagDeterminantCalculated(false), precision(2), flagProcess(false), os(&cout), sqMat(nullptr) {}

        // determinant: receives matrix, precision, showProcess flag, and output stream =======
        T determinant(sqMatrix<T>& sq, int prec, bool showProcess, ostream& out) {
            sqMat = &sq;
            os    = &out;
            flagDeterminantCalculated = false;

            setCalculationPrecision(prec);
            showDetProcess((int)sq.size, showProcess);

            int sz    = (int)sqMat->size;
            T** arr2D = build2D(sz);

            // Print original matrix ==========================================================
            *os << endl;
            print2dAs1DArr(arr2D, sz, *os);

            // When showing process, print a header line then process inside determinantP =====
            if (flagProcess) {
                *os << endl;
            }

            // Call determinantP to calculate =================================================
            determinantValue          = determinantP(arr2D, sz);
            flagDeterminantCalculated = true;

            // Print result ===================================================================
            *os << endl << "Determinant is " << determinantValue << endl;

            // Clean up allocated memory ======================================================
            free2D(arr2D, sz);
            return determinantValue;
        }

        // printDeterminant: if determinant not yet called, call determinant ==================
        void printDeterminant(sqMatrix<T>& sq) {
            if (!flagDeterminantCalculated) {
                sqMat = &sq;
                int sz    = (int)sq.size;
                T** arr2D = build2D(sz);
                determinantValue          = determinantP(arr2D, sz);
                flagDeterminantCalculated = true;
                free2D(arr2D, sz);
            }
            *os << "Determinant is " << determinantValue << endl;
        }
    };

} // end namespace MatrixDetPhearom ===========================================================

//  Part 1 - randomSquareMatrix template function =============================================
template <class T>
void randomSquareMatrix(T* arr, const size_t arrayLen, int maxNumSize, bool negNum = true, int precise = 0) {
    if (!is_same<T, long>::value && !is_same<T, double>::value) {
        cout << "Square Matrix data type must be either Long or Double." << endl;
        return;
    }
    if (arrayLen < 4) {
        cout << "Square Matrix is too small - minimum size is 4 - 2 rows x 2 cols." << endl;
        return;
    }

    // Confirm it is actually a square matrix =================================================
    double tmp  = static_cast<double>(arrayLen);
    int    size = static_cast<int>(sqrt(tmp));
    if (sqrt(tmp) != static_cast<double>(size)) {
        cout << "Array is not a square matrix." << endl;
        return;
    }

    // Note: Research the tertiary operator ====================================================
    maxNumSize = (maxNumSize < 2 || maxNumSize > MAX_NUM_SIZE) ? 2 : maxNumSize;
    int precision = (precise < 1 || precise > MAX_PRECISION) ? 2 : precise;

    NEGATIVE = negNum;

    SET_WIDTH = static_cast<int>(ceil(log10(maxNumSize))) + (negNum ? 1 : 0) + 1;

    if (is_same<T, double>::value) {
        cout.setf(ios::fixed);
        cout.setf(ios::showpoint);
        cout.precision(precision);
        SET_WIDTH += precision + 1;  // +1 for decimal point ==================================
    }

    long long diviser = static_cast<long long>(pow(10, precision));
    long long scaledMax = static_cast<long long>(maxNumSize) * diviser;

    srand(static_cast<unsigned int>(time(NULL)));

    for (size_t i = 0; i < arrayLen; ++i) {
        long long raw = rand() % scaledMax;
        int sign = (rand() % 2 == 0 || !negNum) ? 1 : -1;
        arr[i] = static_cast<T>(raw * sign) / static_cast<T>(diviser);
    }
}

// main function with test cases for the determinant calculation ================================
int main()
{
    using MatrixDetPhearom::sqMatrix;
    using MatrixDetPhearom::det;

    // TEST: 2x2 double, expected det = 12,154.307 ============================================
    cout << "\nTEST: 2x2 double (expected det = 12,154.307)" << endl;
    {
        SET_WIDTH = 9;
        double arr[4] = {89.234, 100.2,
                        -55.221, 74.2};
        sqMatrix<double> mat(arr, 2);
        det<double> determ;
        determ.determinant(mat, 3, false, cout);
    }

    // TEST: 3x3 long, expected det = -12 =====================================================
    cout << "\nTEST: 3x3 long (expected det = -12)" << endl;
    {
        SET_WIDTH = 4;
        long arr[9] = {1,2,3,
                       2,3,1,
                       3,2,1};
        sqMatrix<long> mat(arr, 3);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // TEST: 3x3 long, expected det = -18 =====================================================
    cout << "\nTEST: 3x3 long (expected det = -18)" << endl;
    {
        SET_WIDTH = 4;
        long arr[9] = {5,2,-1,
                       3,0, 1,
                       1,4,-2};
        sqMatrix<long> mat(arr, 3);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // TEST: 3x3 double all zeros, expected det = 0 ===========================================
    cout << "\nTEST: 3x3 double all zeros (expected det = 0)" << endl;
    {
        SET_WIDTH = 6;
        double arr[9] = {0,0,0,
                         0,0,0,
                         0,0,0};
        sqMatrix<double> mat(arr, 3);
        det<double> determ;
        determ.determinant(mat, 2, false, cout);
    }

    // TEST: 4x4 long, expected det = -285 ====================================================
    cout << "\nTEST: 4x4 long (expected det = -285)" << endl;
    {
        SET_WIDTH = 5;
        long arr[16] = {1, 2,-3,-4,
                        2,-1, 0, 3,
                        6, 1, 1,-2,
                        0, 2, 4, 3};
        sqMatrix<long> mat(arr, 4);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // TEST: 4x4 long identity, expected det = 1 ==============================================
    cout << "\nTEST: 4x4 long identity (expected det = 1)" << endl;
    {
        SET_WIDTH = 4;
        long arr[16] = {1,0,0,0,
                        0,1,0,0,
                        0,0,1,0,
                        0,0,0,1};
        sqMatrix<long> mat(arr, 4);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // TEST: 5x5 long, expected det = 442,908,157 =============================================
    cout << "\nTEST: 5x5 long (expected det = 442,908,157)" << endl;
    {
        SET_WIDTH = 6;
        long arr[25] = { 2, -11, 34,  0,  1,
                        22,-111, 20,  5, -6,
                         3,  -1,  7, 99, 25,
                       -47, -50, 26, 33,  0,
                         9,  -7, 88, 21, 32};
        sqMatrix<long> mat(arr, 5);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // TEST: 6x6 long, expected det = -245,330 ================================================
    cout << "\nTEST: 6x6 long (expected det = -245,330)" << endl;
    {
        SET_WIDTH = 6;
        long arr[36] = { 3, -9,  6,  0,  6, 13,
                        -3, -8,  6,-11,-12, -4,
                        -6, -8,-12, -4,  0,-14,
                        -7,  2, -6, -2,-13,  9,
                         7,-10, 13, -2,  9, -7,
                         0,  8,  5,  2,-12, -5};
        sqMatrix<long> mat(arr, 6);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // TEST: 6x6 double, expected det = -8,927,545.668610 =====================================
    cout << "\nTEST: 6x6 double (expected det = -8,927,545.668610)" << endl;
    {
        SET_WIDTH = 9;
        double arr[36] = { 14.6, -3.2,  2.3, -4.6,  9.4,  1.4,
                           -6.4,  4.3, -1.1, -9.0,-14.2, -1.7,
                           -3.6,  1.4,  7.6, 11.8,  3.9,-12.8,
                          -12.9,  6.0,-14.9,  3.0, 12.6, -8.4,
                            6.6,  7.8,  7.9,-10.4, 12.2,  0.2,
                           -4.7,  3.9,  2.3, -7.0, 14.7,-12.6};
        sqMatrix<double> mat(arr, 6);
        det<double> determ;
        determ.determinant(mat, 6, false, cout);
    }

    // TEST: 10x10 long, expected det = -28,048 ===============================================
    cout << "\nTEST: 10x10 long (expected det = -28,048)" << endl;
    {
        SET_WIDTH = 4;
        long arr[100] = { 0, 0, 1,-1, 0,-2, 0,-1, 0,-2,
                          0, 2,-2,-2, 1, 0,-2, 0, 1,-1,
                          0, 2, 1, 2, 1,-1,-1,-2, 2, 0,
                         -1, 0, 1,-1, 2, 0, 1,-2, 0,-1,
                          1, 0,-1,-1, 1,-2,-1, 2,-1, 0,
                          0, 0,-1, 2,-2, 1, 2, 0, 1, 0,
                          2, 0, 0,-1, 2, 0, 0, 0, 0,-1,
                         -1,-2,-2, 0, 0,-1, 0, 2, 0,-2,
                          1, 2, 1, 1, 0, 2,-1, 0, 0,-1,
                         -2, 2, 0, 1, 2, 0, 2,-1, 2, 0};
        sqMatrix<long> mat(arr, 10);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // ** Note: depending on the speed of your computer, the following determinant will take several seconds to compute.
    // If you decide to store the calculation results in a file, it will take a while to write, and the file will be very
    // large! 239,500,800 calculations stored!!
    // TEST: 12x12 long, expected det = 15,320 ================================================
    cout << "\nTEST: 12x12 long (expected det = 15,320)" << endl;
    {
        SET_WIDTH = 4;
        long arr[144] = {-2,-2,-2, 1, 1,-2,-1,-1, 1, 0, 2, 2,
                         -1, 2, 0, 2, 0,-1, 1,-2, 0, 2, 2, 1,
                          0, 0, 0,-1,-1,-1, 0, 2, 0,-1,-2, 0,
                          2, 1, 0, 0,-1, 0,-2,-2,-2, 0, 2,-2,
                          2, 0,-1,-1,-2, 0, 0, 0, 1, 1, 0, 0,
                          2, 0, 0,-1,-1, 1, 0, 0, 0, 2, 0, 0,
                          0,-2, 1,-1, 1,-2, 2, 2,-1, 0, 2, 2,
                          2,-2, 1,-1, 0,-2, 0, 2,-2,-1, 1,-1,
                         -1, 2, 0,-2, 2, 0,-1, 1, 2, 0, 2, 2,
                          1, 2, 2, 1, 1, 1, 0, 1, 2, 0,-1, 0,
                          2,-2, 1, 1, 0,-2, 1, 2, 0,-1,-1, 0,
                          2,-2, 1, 0,-1,-1,-2, 2,-1, 0, 0, 0};
        sqMatrix<long> mat(arr, 12);
        det<long> determ;
        determ.determinant(mat, 0, false, cout);
    }

    // Testing both long and double data types ================================================

    // TEST: 4x4 random long ================================================================
    cout << "\nTEST: 4x4 random long" << endl;
    {
        long arr[16];
        randomSquareMatrix(arr, 16, 98); //arr of len 16, largest num = 98, negative true, precision 0

        long result;
        det<long> determ;
        sqMatrix<long> mat(arr, 4);
        result = determ.determinant(mat, 0, true, cout);

        cout << mat;  //extraction operator overload - same as mat.print();
        cout << result;
        cout << endl;
    }

    // TEST: 4x4 random double ==============================================================
    cout << "\nTEST: 4x4 random double" << endl;
    {
        double arr[16];
        randomSquareMatrix<double>(arr, 16, 15, true, 3); //arr of len 16, largest num = 15, negative true, precision 3

        double result;
        det<double> determ;
        sqMatrix<double> mat(arr, 4);   //sqMatrix of 4 rows and 4 cols.
        result = determ.determinant(mat, 2, true, cout); //precision 2

        cout << mat;  //extraction operator overload - same as mat.print();
        cout << result;
        cout << endl;
    }

    // TEST: File output — 3x3 double written to output.txt ==================================
    cout << "\nTEST: File output (output.txt)" << endl;
    {
        SET_WIDTH = 8;
        ofstream fout;
        fout.open("output.txt");
        double arr[9] = { 14.11, -19.16,  -7.52,
                         -11.13,  15.12,  16.52,
                           8.74,  13.13,   9.48};
        sqMatrix<double> mat(arr, 3);
        det<double> determ;
        determ.determinant(mat, 2, false, fout);
        fout.close();
        cout << "Written to output.txt" << endl;
    }
    return EXIT_SUCCESS;
}
