# src/deeprbp/data_preparation/data_module.py

import os
import pandas as pd
import lightning as L

from ..data_loading.config_loader import ConfigParser
from .prepare_data import PrepareData
from ..util.utils import print_if_main, adjust_batch_size, print_section_separator

class DeepRBPDataModule(L.LightningDataModule):
    """
    A PyTorch Lightning DataModule for preparing and loading data related to RNA-binding proteins (RBPs), genes, and transcripts.

    This DataModule handles the loading, processing, and splitting of datasets for training, validation, and testing. 
    It leverages configuration settings provided through a ConfigParser object and manages data preparation steps 
    such as scaling and creating tensor datasets.

    Attributes:
        config (ConfigParser): Configuration parser containing all relevant settings for data loading and processing.
        output_dir (str): Directory where processed data and outputs will be saved.
        num_workers (int): Number of subprocesses to use for data loading. Default is 0 (no multiprocessing).
        verbose (int): Verbosity level for logging. Higher values increase the amount of output generated. 
                       Default is 1 (basic logging).
        getBM (pd.DataFrame): DataFrame containing mapping information for transcripts and genes, loaded from a CSV file.
        trans_col_name (str): Name of the column in the DataFrame that contains transcript identifiers. 
                              Default is "Transcript_ID".
        gene_col_name (str): Name of the column in the DataFrame that contains gene identifiers. 
                             Default is "Gene_ID".
        train_path_files (str): Path(s) to the training data files.
        val_fraction (float): Fraction of the training data to be used for validation.
        test_path_files (str): Path(s) to the test data files, if available.
        train_batch_size (int): Batch size for the training dataset.
        val_batch_size (int): Batch size for the validation dataset.
        sample_category (str): Colname in metadata referred to sample category used for stratied splitting of data.
        toy_sample_fraction (float or None): Fraction of samples to be used for a toy dataset.
        prep_data (PrepareData): Instance of PrepareData for handling the loading and preparation of datasets.
    """
    def __init__(self, config: ConfigParser, output_dir: str, num_workers: int = 0, verbose: int = 1):
        super().__init__()
        self.config = config
        self.num_workers = num_workers
        self.verbose = verbose
        self.output_dir = output_dir

        # Load the mapping DataFrame from the specified path in the configuration
        self.getBM = pd.read_csv(self.config.get('getBM_path'))
        self.trans_col_name=self.config.get('trans_col_name', default="Transcript_ID") # just used on create_tensor_dataset
        self.gene_col_name=self.config.get('gene_col_name', default="Gene_ID")
        
        # Load paths for training and testing data)
        self.test_path_files = self.config.get('test_path_files', None)
        
        # A. Classic full-dataset path
        self.train_path_files = self.config.get('train_path_files', None)  
        self.val_fraction = self.config.get('test_fraction', None)
        
        # B. Optional: pre-split dataset paths for reproducibility
        self.pre_split_train_path = self.config.get('pre_split_train_path', None)
        self.pre_split_val_path = self.config.get('pre_split_val_path', None)
        
        if self.pre_split_train_path and self.train_path_files:
            raise ValueError("[DeepRBPDataModule] ❌ Specify either 'pre_split_train_path' or 'train_path_files', not both.")
        if self.pre_split_val_path and self.val_fraction:
            raise ValueError("[DeepRBPDataModule] ❌ Specify either 'pre_split_val_path' or 'val_fraction', not both.")
        
        # Load batch sizes for training and validation
        self.train_batch_size = self.config.get('train_batch_size', 128) 
        self.val_batch_size = self.config.get('val_batch_size', 256)
        
        # Load sampling information
        self.sample_category = self.config.get('sample_category', None) 
        self.split_mode = self.config.get('split_mode', 'sample')
        self.group_column = self.config.get('group_column', None)
        self.tcga_patient = self.config.get('tcga_patient', False)
        self.group_n_splits = self.config.get('group_n_splits', None)
        self.group_fold = self.config.get('group_fold', None)
        self.split_seed = self.config.get('split_seed', 42)
        if self.split_mode == "group" and (
            self.pre_split_train_path or self.pre_split_val_path
        ):
            raise ValueError(
                "[DeepRBPDataModule] split_mode='group' requires "
                "automatic Train/Validation splitting; "
                "pre-split paths bypass DataSplitter. "
                "Verify pre-split manifests independently."
            )
        self.toy_sample_fraction = self.config.get('sample_fraction', None) # Used for filtering samples
        self.select_category = self.config.get('select_category', None) # new
        self.disease_condition = self.config.get('disease_condition', None) # new
        self.select_condition = self.config.get('select_condition', None) # new
        
        # Initialize the PrepareData instance for data preparation
        self.prep_data = PrepareData(self.getBM, self.trans_col_name, self.gene_col_name, 
                                     self.sample_category, self.output_dir, self.verbose) 

        # Logic added for refitting scaler on new data (example: real knockdown data)
        self.scaler_mode = self.config.get('scaler_mode', default="tcga")                                     
        
        # Flags to check if data has already been prepared or set up
        self.is_train_setup = False
        self.is_test_setup = False
    
    def setup(self, stage=None):
        """Split, transform data and create tensor datasets. Called on each GPU separately - stage defines if we are at fit or test step.
        Setup is called from every process across all the nodes. Setting state here is recommended.
        """
        if stage == 'fit' or stage is None:
            if not self.is_train_setup:
                print_if_main("[DeepRBPDataModule] 🛠 Setting up Training data ...")

                if self.pre_split_train_path and self.pre_split_val_path:
                    print_if_main("[DeepRBPDataModule] 📂 Loading pre-split training and validation datasets ...")
                    self.train_data = self.prep_data.load_data(path=self.pre_split_train_path)
                    self.val_data = self.prep_data.load_data(path=self.pre_split_val_path)
                    print(self.train_data)
                    print(self.val_data)

                else:
                    print_if_main("[DeepRBPDataModule] 📂 Loading full dataset and splitting into train/val ...")
                    self.training_all_data = self.prep_data.load_data(
                        path=self.train_path_files, 
                        sample_fraction=self.toy_sample_fraction,
                        select_category=self.select_category,
                        disease_condition=self.disease_condition,
                        select_condition=self.select_condition
                    )
                    print_if_main("[DeepRBPDataModule] 🛠 Dividing data into Training and Validation ...")
                    # Split data on train and validation
                    self.train_data, self.val_data = self.prep_data.split_data(
                        self.training_all_data, self.val_fraction,
                        split_mode=self.split_mode, group_column=self.group_column,
                        tcga_patient=self.tcga_patient, group_n_splits=self.group_n_splits,
                        group_fold=self.group_fold, seed=self.split_seed
                    )
                    self.prep_data.save_split_data(self.train_data, self.val_data)
                
                # Transform data
                self.prep_data.fit_scaler(self.train_data) 
                self.train_data, self.val_data = self.prep_data.scale_train_val_data(self.train_data, self.val_data)
                
                # Create the tensor dataset
                self.train_dataset = self.prep_data.create_tensor_dataset(self.train_data)
                self.val_dataset = self.prep_data.create_tensor_dataset(self.val_data)
                print_section_separator()
                
                # Print the shapes of the resulting tensors and layers details only on rank 0  
                if self.trainer is not None and hasattr(self.trainer, 'is_global_zero') and self.trainer.is_global_zero:
                    self.train_dataset.print_tensor_shapes() 
                    self.val_dataset.print_tensor_shapes() 
                self.is_train_setup = True 
            else:
                print_if_main("[DeepRBPDataModule] 🔍 Training and validation data already set up; skipping setup.")
        
        if stage == 'test' or stage is None:
            if not self.is_test_setup:
                # Loading test data
                print_if_main("[DeepRBPDataModule] 🛠 Setting up Test data...")
                self.test_data = self.prep_data.load_data(path=self.test_path_files)
                
                ### ### ### ### ### ### ### ### section to be updated
                # Try to get scaler_dir from config, fallback to output_dir/data
                # scaler_path = self.config.get('scaler_dir', os.path.join(self.output_dir, 'data'))
                # if self.prep_data.scaler is None:
                #     self.prep_data.load_scaler(scaler_path)
                #     # en el punto 4 me gustaría que hubiera mas info acerca de esto con buenas practicas, normalmente se va a usar el scaler que ya está guardado en output_dir/data pero si hay un scaler_dir en config lo carga de ahi.
                ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
                print_if_main(f"[DeepRBPDataModule] 🔧 scaler_mode = {self.scaler_mode}")

                if self.scaler_mode == "tcga":
                    # 1) SCALER TRAINED ON TCGA-MODEL (DEFAULT) 
                    scaler_path = self.config.get('scaler_dir', os.path.join(self.output_dir, 'data'))
                    print_if_main(f"[DeepRBPDataModule] 📥 Loading TCGA scaler from: {scaler_path}")

                    if self.prep_data.scaler is None:
                        self.prep_data.load_scaler(scaler_path)

                elif self.scaler_mode == "fit_new":
                    # 2) REFIT SCALER ON NEW DATA (example: real knockdown data)
                    print_if_main("[DeepRBPDataModule] 🔄 Fitting NEW scaler using real test data (KDs)...")

                    # fit scaler on test RBPs
                    self.prep_data.fit_scaler(self.test_data)

                else:
                    raise ValueError(f"Unknown scaler_mode: {self.scaler_mode}")

                self.test_data = self.prep_data.scale_data(self.test_data)
                self.test_dataset = self.prep_data.create_tensor_dataset(self.test_data)
                
                if self.trainer is not None and hasattr(self.trainer, 'is_global_zero') and self.trainer.is_global_zero:
                    self.test_dataset.print_tensor_shapes() 
                self.is_test_setup = True
            else:
                print_if_main("[DeepRBPDataModule] 🔍 Test data already set up; skipping setup.")

    def train_dataloader(self):
        """Returns loader for training set"""
        train_data_loader = self.prep_data.create_data_loader(
                    self.train_dataset, batch_size=adjust_batch_size(self.train_dataset, self.train_batch_size), 
                    shuffle = True, drop_last = True, num_workers = self.num_workers
        )
        return train_data_loader

    def val_dataloader(self):
        """Returns loader for validation set"""
        val_data_loader = self.prep_data.create_data_loader(
                    self.val_dataset, batch_size=adjust_batch_size(self.val_dataset, self.val_batch_size), 
                    shuffle = False, drop_last = False, num_workers = self.num_workers
        )
        return val_data_loader

    def test_dataloader(self):
        """Returns loader for test set"""
        test_data_loader = self.prep_data.create_data_loader(
                    self.test_dataset, batch_size=len(self.test_dataset), shuffle = False, drop_last = False, num_workers = self.num_workers
        )
        # Use a large batch size to ensure all samples are included for predictions.
        return test_data_loader

    def predict_dataloader(self, mode='test', custom_loader=None):
        """Returns loader for prediction set based on the specified mode.
        
        Args:
            mode (str): The mode can be 'train', 'val', 'test', or 'predict'. Default is 'test'.
            custom_loader (DataLoader, optional): A custom DataLoader to use when mode is 'predict'.

        Returns:
            DataLoader: The appropriate DataLoader for predictions.
        
        Raises:
            ValueError: If an invalid mode is provided. The mode must be one of 'train', 'val', 'test', or 'predict'.
     
        Note:
            This method is designed to be used with the `predict` method of the PyTorch Lightning `Trainer`. 

            ```python
            # Assuming 'trainer' is an instance of the Trainer class and 'model' is your PyTorch Lightning model:
            
            # To get predictions on the training dataset:
            data_module = DeepRBPDataModule(config, output_dir)
            train_predictions = trainer.predict(model, datamodule=data_module.predict_dataloader(mode='train'))

            # To get predictions on the validation dataset:
            val_predictions = trainer.predict(model, datamodule=data_module.predict_dataloader(mode='val'))

            # To get predictions on the test dataset:
            test_predictions = trainer.predict(model, datamodule=data_module.predict_dataloader(mode='test'))
        ```
        """
        if mode == 'train':
            return self.train_dataloader()
        elif mode == 'val':
            return self.val_dataloader()
        elif mode == 'test':
            return self.test_dataloader()
        elif mode == 'predict':
            if custom_loader is None:
                raise ValueError("A custom DataLoader must be provided when mode is 'predict'.")
            return custom_loader
        else:
            raise ValueError("Invalid mode. Choose 'train', 'val', 'test', or 'predict'.")
        
        