#include <cstdio>

int main() {
    float a = 5.0f;
    for (int i=0; i<1; ++i) {
        float a = 3.0f; 
        printf("%f", a); // will print 3.0f, but watch window and hover will show a = 5.0f.
    }
}