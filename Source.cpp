#include <stdio.h>
#include <vector>
#include <cmath>
#include <stdexcept>

template <typename T>
class Matrix : public std::vector<std::vector<T>> {
public:

    Matrix(int _row, int _col) : std::vector<std::vector<T>>(_row, std::vector<T>(_col)) {};

    void Print_Matrix_Double() {
        int rows = (int)this->size();
        int columns = (int)(*this)[0].size();
        for (int i = 0; i < rows;i++) {
            for (int j = 0; j < columns;j++) {
                printf("%.2f ", (double)(*this)[i][j]);
            }
            printf("\n");
        }
        printf("\n");
    }

    //solver
    std::vector<T> Gauss() {

        //empty matrix checker
        if (this->empty() || (*this)[0].empty()) {
            return {};
        }

        //single column checker
        if ((int)(*this)[0].size() == 1) {
            throw std::exception("No parameters in matrix");
        }

        //variables
        int rows = (int)this->size();
        int columns = (int)(*this)[0].size();
        int vars = columns - 1;
        int zero_columns = 0;

        int inf_solves = 0;

        const T zero_like = 1e-6;
        int rank_row = 0;

        Print_Matrix_Double();

        for (int col = 0; col < vars;col++) {
            T max_in_all_column = 0;

            //max from all column
            for (int i = 0; i < rows; i++) {
                if (std::abs((*this)[i][col]) > max_in_all_column) {
                    max_in_all_column = std::abs((*this)[i][col]);
                }
            }

            //фулл нули
            if (max_in_all_column < zero_like) {
                zero_columns++;
            }
        }

        //diagonal view
        for (int col = 0; col < vars && rank_row < rows; col++) {
            
            //lead row and max from next rows
            int lead_row = rank_row;
            T max_in_column = 0;
            
            for (int i = rank_row; i < rows; i++) {
                if (std::abs((*this)[i][col]) > max_in_column) {
                    max_in_column = std::abs((*this)[i][col]);
                    lead_row = i;
                }
            }

            //zeros in next rows
            if (max_in_column < zero_like) {
                continue;
            }

            //swap for diagonal view
            if (lead_row != rank_row) {
                std::vector<T> temp = (*this)[rank_row];
                (*this)[rank_row] = (*this)[lead_row];
                (*this)[lead_row] = temp;
            }

            //zero-ing other rows
            for (int i = 0; i < rows; i++) {
                if (i != rank_row) {
                    T multi = (*this)[i][col] / (*this)[rank_row][col];
                    for (int j = col; j < columns; j++) {
                        (*this)[i][j] -= multi * (*this)[rank_row][j];
                    }
                }
            }
            rank_row++;
            Print_Matrix_Double();
        }

        //0 = a check
        for (int i = rank_row; i < rows; i++) {
            if (std::abs((*this)[i][columns - 1]) > zero_like) {
                throw std::invalid_argument("No solves, system underdetermined");
            }
        }

        //printf ("%i %i %i\n",rank_row,zero_columns,vars);

        //t columns check
        if (rank_row + zero_columns < vars) {
            inf_solves = 1;
        }
        
        //result vector
        std::vector<T> result(rank_row);
        int result_counter = 0;

        //result solving
        for (int i = 0; i < vars; i++) {
            T max_in_column = 0;
            for (int j = result_counter; j < rows; j++) {
                if (std::abs((*this)[j][i]) > max_in_column) {
                    max_in_column = std::abs((*this)[j][i]);
                }
            }
            if (max_in_column > zero_like) {
                if (result_counter >= rank_row) {
                    break;
                }
                double divider = (*this)[result_counter][i];
                for (int k = 0; k < columns; k++) {
                    (*this)[result_counter][k] /= divider;
                }
                result[result_counter] = (*this)[result_counter][columns - 1] ;
                result_counter++;

            }
        }

        Print_Matrix_Double();

        //printf("solved, flag = %i\n\n",inf_solves);

        int x_num = 1;

        //printing
        if (inf_solves == 1) {
            for (int i = 0; i < result_counter;i++) {
                printf("x%i = %.2f ",x_num, (double)result[i]);
                x_num++;
                int columns_skipped = 0;
                int t_num = 1+i;
                for (int j = i; j < vars;j++) {
                    if (std::abs((double)(*this)[i][j]) > zero_like) {
                        if ((j != i+columns_skipped) && ((double)(*this)[i][j] >= 0)) {
                            printf("- %.2f*t%i ", (double)(*this)[i][j],t_num );
                            t_num++;
                        }
                        else if (j != i+columns_skipped) {
                            printf("+ %.2f*t%i ", std::abs((double)(*this)[i][j]),t_num );
                            t_num++;
                        }
                    }
                    else {
                        columns_skipped++;
                        t_num++;
                    }
                }
                printf("\n");
            }
        }
        else {
            for (int i = 0; i < result_counter;i++) {
                printf("x%i = %.2f ", x_num, (double)result[i]);
                x_num++;
                printf("\n");
            }
        }

        return result;
    }

};

int main() {
    
    int rows, columns;

    printf("rows columns\n");
    scanf_s("%i %i", &rows, &columns);
    printf("\n");

    Matrix<double> matrix(rows, columns);

    try {
        for (int i = 0; i < rows;i++) {
            for (int j = 0; j < columns; j++) {
                scanf_s("%lf", &matrix[i][j]);
            }
            printf("\n");
        }
        auto res = matrix.Gauss();
    }
    catch (const std::exception& e) {
        printf("Error: %s\n\n", e.what());
    }
    
    //  2  1 -1   8
    // -3 -1  2 -11
    // -2  1  2  -3

    //  2  1 -1   8      -3 -1  2 -11       -2  1  2  -3


    
    // 1  1  2
    // 1  1  3

    // 1  1  2      1  1  3


    
    // 1  2  3   6
    // 2  4  6  12

    // 1  2  3   6         2  4  6  12



    // 1  2  3   6
    // 2  5  7  13

    // 1  2  3   6         2  5  7  13



    // 1  0  0  1
    // 0  0  1  1

    // 1  0  0  1        0  0  1  1



    // 2  2  4  5
    // 2  2  3  7
    
    // 2  2  4  5       2  2  3  7

    return 0;
}