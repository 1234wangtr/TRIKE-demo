#include <iostream>

using namespace std;

const int n = 40;
const int r = n/2;
const int w = 6;
const int v = w/2;

int col_interact[n][n];

int short_poly1_interact[n];
int short_poly2_interact[n];

int col_poly1_max = 0;
int col_poly2_max = 0;

char poly1[r];
char poly2[r];
/*
what is matrix be like?

p1[0]	p1[r-1]	...	...	p1[1]	p2[0]	p2[r-1]	...	...	p2[1]
p1[1]	p1[0]					p2[1]
p1[2]	p1[1]					p2[2]
...
...
...
p1[r-1]	p1[r-2]	...	...	p1[0]	p2[r-1]

*/

void printHMatrix(){
    cout<<"Whole Matrix:"<<endl;
    for(int i=0;i<r;i++){
        for(int j=0;j<r;j++){
            cout<<(int)poly1[(i-j+r)%r];
        }
        for(int j=0;j<r;j++){
            cout<<(int)poly2[(i-j+r)%r];
        }cout<<endl;
    }
}

void getRandVec(char a[],int len, int weight) {
	long long maxi = 1<<30;
	maxi *= 2;
	maxi -= maxi%len;
	int imaxi = maxi;
	//cout<<"len="<<len<<" imaxi="<<imaxi<<endl;

	for (int i = 0; i < len; i++) {
		a[i] = 0;
	}
	int sum = 0;
	while (sum < weight) {
		int rd = rand()%len;
		if(rd>imaxi)continue;
		if (a[rd] == 0) {
			a[rd] = 1;
			sum++;
		}
	}
	return;
}

int initColumnInteract0(){
	// init with all 0
	for(int i=0;i<n;i++){
		for(int j=0;j<n;j++){
			col_interact[i][j]=0;
		}
	}

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;

	// column i
	for(int i=0;i<1;i++){
		// poly1 interact poly1
		for(int j=0;j<v;j++){
			// row idx[j]+i = 1
			int tmpRow = (idx1[j]+i+r)%r;
			for(int l=0;l<v;l++){
				int tmpCol = (tmpRow-idx1[l]+r)%r;
				col_interact[i][tmpCol]++;
			}
		}
        // poly1 interact poly2
		for(int j=0;j<v;j++){
			// row idx[j]+i = 1
			int tmpRow = (idx1[j]+i+r)%r;
			for(int l=0;l<v;l++){
				int tmpCol = (tmpRow-idx2[l]+r)%r + r;
				col_interact[i][tmpCol]++;
			}
		}
	}

	for(int i=0;i<1;i++){
		// poly2 interact poly1
		for(int j=0;j<v;j++){
			// row idx[j]+i = 1
			int tmpRow = (idx2[j]+i+r)%r;
			for(int l=0;l<v;l++){
				int tmpCol = (tmpRow-idx1[l]+r)%r;
				col_interact[i+r][tmpCol]++;
			}
		}
        // poly1 interact poly2
		for(int j=0;j<v;j++){
			// row idx[j]+i = 1
			int tmpRow = (idx2[j]+i+r)%r;
			for(int l=0;l<v;l++){
				int tmpCol = (tmpRow-idx2[l]+r)%r + r;
				col_interact[i+r][tmpCol]++;
			}
		}
	}

    int tmp_p1_max = 0;
    for(int i=0;i<r;i++){
        
    }
    return 0;
}

int initColumnInteract(){
	// init with all 0
	for(int i=0;i<n;i++){
		short_poly1_interact[i] = short_poly2_interact[i] = 0;
	}

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;

	// column i
	
    // poly1 interact poly1
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx1[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx1[l]+r)%r;
            short_poly1_interact[tmpCol]++;
        }
    }
    // poly1 interact poly2
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx1[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx2[l]+r)%r + r;
            short_poly1_interact[tmpCol]++;
        }
    }
	

	
    // poly2 interact poly1
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx2[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx1[l]+r)%r;
            short_poly2_interact[tmpCol]++;
        }
    }
    // poly1 interact poly2
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx2[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx2[l]+r)%r + r;
            short_poly2_interact[tmpCol]++;
        }
    }
	

    int tmp_p1_max = 0;
    for(int i=1;i<r;i++){
        if(short_poly1_interact[i]>tmp_p1_max){
            tmp_p1_max = short_poly1_interact[i];
            col_poly1_max = i;
        }
    }

    int tmp_p2_max = 0;
    for(int i=r;i<n;i++){
        if(short_poly2_interact[i]>tmp_p2_max){
            tmp_p2_max = short_poly2_interact[i];
            col_poly2_max = i;
        }
    }
    cout<<"poly1 interact:"<<endl;
    for(int i=0;i<n;i++)cout<<short_poly1_interact[i];
    cout<<endl;

    cout<<"poly2 interact:"<<endl;
    for(int i=0;i<n;i++)cout<<short_poly2_interact[i];
    cout<<endl;


    cout<<"col_p1_max="<<col_poly1_max<<" col_p2_max="<<col_poly2_max<<endl;
    return 0;
}

void printColumnInteract(){
    cout<<"printColumnInteract"<<endl;
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){
            cout<<col_interact[i][j];
        }cout<<endl;
    }
}

void checkSmallPar(){
    getRandVec(poly1,r,v);
    getRandVec(poly2,r,v);
    printHMatrix();
    initColumnInteract();
    printColumnInteract();
}

int main(){
    checkSmallPar();
    system("pause");
    return 0;
}