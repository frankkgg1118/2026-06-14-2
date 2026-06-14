#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

using namespace std;

// 1. 定義 R^n 空間的計值內積 (Point-evaluation inner product)
double dot_product(const vector<double>& a, const vector<double>& b) {
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        sum += a[i] * b[i];
    }
    return sum;
}

int main() {
    // 題目需求：在 -1 到 +1 之間取超過 100 點
    // 這裡精確取 N = 201 點（可自由調整更大，點數越多越逼近連續積分）
    const int N = 201;
    vector<double> x(N);

    // 宣告標準基底 u1, u2, u3 在各取樣點的向量
    vector<double> u1(N), u2(N), u3(N);

    // 2. 初始化取樣點與標準基底向量
    for (int i = 0; i < N; ++i) {
        // 將索引 i 均勻映射到 [-1.0, 1.0]
        x[i] = -1.0 + i * (2.0 / (N - 1));

        u1[i] = 1.0;          // 標準基底 1
        u2[i] = x[i];         // 標準基底 x
        u3[i] = x[i] * x[i];   // 標準基底 x^2
    }

    // 宣告正交基底 v1, v2, v3
    vector<double> v1(N), v2(N), v3(N);

    // 3. 執行葛蘭–史密特正交程序 (Gram-Schmidt Process)

    // 步驟 1：v1 = u1
    v1 = u1;

    // 步驟 2：v2 = u2 - ( <u2, v1> / <v1, v1> ) * v1
    double alpha = dot_product(u2, v1) / dot_product(v1, v1);
    for (int i = 0; i < N; ++i) {
        v2[i] = u2[i] - alpha * v1[i];
    }

    // 步驟 3：v3 = u3 - ( <u3, v1> / <v1, v1> ) * v1 - ( <u3, v2> / <v2, v2> ) * v2
    double beta1 = dot_product(u3, v1) / dot_product(v1, v1);
    double beta2 = dot_product(u3, v2) / dot_product(v2, v2);
    for (int i = 0; i < N; ++i) {
        v3[i] = u3[i] - beta1 * v1[i] - beta2 * v2[i];
    }

    // 4. 重新檢查與驗證輸出
    cout << fixed << setprecision(6);
    cout << "========================================================\n";
    cout << "  範例 8 雷建德多項式正交性驗證 (計值內積法, N = " << N << ")\n";
    cout << "========================================================\n";

    // 驗證投影係數是否符合課本理論值
    cout << "[核心投影係數檢查]" << endl;
    cout << "課本步驟 2 之中間值 <u2, v1> / ||v1||^2 應為 0 (奇函數積分消去)。 程式計算值 = " << alpha << endl;
    cout << "課本步驟 3 之關鍵值 <u3, v1> / ||v1||^2 應接近 1/3 (0.333333)。 程式計算值 = " << beta1 << endl;
    cout << "課本步驟 3 之中間值 <u3, v2> / ||v2||^2 應為 0 (奇函數積分消去)。 程式計算值 = " << beta2 << endl;
    cout << "\n";

    // 抽樣列印部分節點，驗證結果向量與理論多項式的採樣值是否相符
    cout << "[取樣點數值比對 (驗證 v3 是否等於 x^2 - 1/3)]" << endl;
    cout << setw(10) << "x 值"
        << setw(18) << "GS 程式計算值 (v3)"
        << setw(18) << "課本理論值"
        << setw(15) << "絕對誤差" << endl;
    cout << "--------------------------------------------------------\n";

    double max_error = 0.0;
    for (int i = 0; i < N; ++i) {
        // 課本範例 8 的理論第三正交基底為 x^2 - 1/3
        double theoretical_v3 = (x[i] * x[i]) - (1.0 / 3.0);
        double error = abs(v3[i] - theoretical_v3);

        if (error > max_error) {
            max_error = error;
        }

        // 每隔 20 點印出一個數據進行肉眼檢查
        if (i % 20 == 0) {
            cout << setw(10) << x[i]
                << setw(18) << v3[i]
                << setw(18) << theoretical_v3
                << setw(15) << error << endl;
        }
    }
    cout << "--------------------------------------------------------\n";
    cout << "在全體 " << N << " 個採樣點中的最大逼近誤差為: " << max_error << endl;
    cout << "========================================================\n";

    return 0;
}